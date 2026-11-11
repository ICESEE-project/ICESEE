/* Persistent ISSM transient-step probe for the pinned PACE build.
 *
 * One FemModel and one MPI/PETSc environment remain live between versioned
 * commands. This worker accepts advance, owned-field export, byte-identical
 * import, bounded friction-only analysis updates and shutdown. It refuses
 * features whose transient-core side effects are not reproduced here. General
 * analyzed state injection and native checkpointing remain F2 gates.
 */

#include <issm.h>

#include <mpi.h>

#include <cmath>
#include <cfloat>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/* The pinned ISSM transient core exports this symbol but not its declaration. */
void transient_step(FemModel* femmodel);

struct OwnedField {
    const char* name;
    int input_enum;
};

static const OwnedField kFields[] = {
    {"Thickness", ThicknessEnum}, {"Surface", SurfaceEnum},
    {"Vx", VxEnum}, {"Vy", VyEnum}, {"bed", BedEnum},
    {"coefficient", FrictionCoefficientEnum},
};

template <class T>
static void write_scalar(std::ofstream& stream, const T& value) {
    stream.write(reinterpret_cast<const char*>(&value), sizeof(T));
}

template <class T>
static T read_scalar(std::ifstream& stream) {
    T value = {};
    stream.read(reinterpret_cast<char*>(&value), sizeof(T));
    if (!stream) throw std::runtime_error("truncated owned-field import");
    return value;
}

struct ImportedSlab {
    int global_size;
    std::vector<int> indices;
    std::vector<IssmDouble> values;
};

static void import_fields(FemModel* model, const std::string& prefix,
                          int rank, int nranks, IssmDouble yts,
                          bool friction_only) {
    char suffix[32] = {};
    std::snprintf(suffix, sizeof(suffix), ".rank%06d.icesee", rank);
    std::ifstream stream(prefix + suffix, std::ios::binary);
    if (!stream) throw std::runtime_error("cannot open owned-field import");
    char magic[8] = {};
    stream.read(magic, sizeof(magic));
    const std::uint32_t version = read_scalar<std::uint32_t>(stream);
    const std::uint32_t recorded_rank = read_scalar<std::uint32_t>(stream);
    const std::uint32_t recorded_nranks = read_scalar<std::uint32_t>(stream);
    const std::uint32_t field_count = read_scalar<std::uint32_t>(stream);
    const double time_years = read_scalar<double>(stream);
    const double seconds_per_year = read_scalar<double>(stream);
    IssmDouble time = 0.0;
    model->parameters->FindParam(&time, TimeEnum);
    if (std::memcmp(magic, "ICEROW02", 8) != 0 || version != 2 ||
        recorded_rank != std::uint32_t(rank) || recorded_nranks != std::uint32_t(nranks) ||
        field_count != sizeof(kFields) / sizeof(kFields[0]) ||
        seconds_per_year != double(yts) ||
        !std::isfinite(time_years) || std::abs(time_years - time / yts) > 1e-12) {
        throw std::runtime_error("owned-field import header or time is incompatible");
    }
    std::vector<ImportedSlab> slabs;
    slabs.reserve(field_count);
    for (const OwnedField& field : kFields) {
        char name[24] = {};
        stream.read(name, sizeof(name));
        const std::uint32_t global_size = read_scalar<std::uint32_t>(stream);
        const std::uint32_t local_size = read_scalar<std::uint32_t>(stream);
        Vector<IssmDouble>* current = NULL;
        GetVectorFromInputsx(&current, model, field.input_enum, VertexPIdEnum);
        int expected_global = 0;
        int expected_local = 0;
        current->GetSize(&expected_global);
        current->GetLocalSize(&expected_local);
        if (std::strncmp(name, field.name, sizeof(name)) != 0 ||
            global_size != std::uint32_t(expected_global) ||
            local_size != std::uint32_t(expected_local)) {
            delete current;
            throw std::runtime_error("owned-field import layout differs from live model");
        }
        ImportedSlab slab;
        slab.global_size = expected_global;
        slab.indices.resize(local_size);
        slab.values.resize(local_size);
        if (local_size) {
            stream.read(reinterpret_cast<char*>(slab.indices.data()),
                        sizeof(int) * local_size);
            stream.read(reinterpret_cast<char*>(slab.values.data()),
                        sizeof(IssmDouble) * local_size);
        }
        if (!stream) {
            delete current;
            throw std::runtime_error("truncated owned-field import rows");
        }
        IssmDouble* current_values = NULL;
        int* current_indices = NULL;
        current->GetLocalVector(&current_values, &current_indices);
        bool valid = true;
        for (std::uint32_t i = 0; i < local_size; ++i) {
            if (slab.indices[i] != current_indices[i] || !std::isfinite(slab.values[i])) {
                valid = false;
                break;
            }
            if (friction_only && field.input_enum == FrictionCoefficientEnum) {
                if (slab.values[i] <= 0.0 ||
                    std::abs(slab.values[i] - current_values[i]) > 25.0) {
                    valid = false;
                    break;
                }
            } else if (std::memcmp(&slab.values[i], &current_values[i],
                                   sizeof(IssmDouble)) != 0) {
                valid = false;
                break;
            }
        }
        xDelete<int>(current_indices);
        xDelete<IssmDouble>(current_values);
        delete current;
        if (!valid) {
            throw std::runtime_error(
                friction_only
                ? "worker-v1 friction import changed layout, another field, or exceeded the bounded increment"
                : "worker-v1 identical import changed a live field");
        }
        slabs.push_back(std::move(slab));
    }
    if (stream.peek() != EOF) throw std::runtime_error("trailing owned-field import bytes");
    for (std::size_t i = 0; i < slabs.size(); ++i) {
        if (friction_only && kFields[i].input_enum != FrictionCoefficientEnum) continue;
        ImportedSlab& slab = slabs[i];
        Vector<IssmDouble> updated(slab.global_size);
        if (!slab.indices.empty()) {
            updated.SetValues(int(slab.indices.size()), slab.indices.data(),
                              slab.values.data(), INS_VAL);
        }
        updated.Assemble();
        InputUpdateFromVectorx(model, &updated, kFields[i].input_enum, VertexPIdEnum);
    }
}

static void export_owned_fields(FemModel* model, const std::string& prefix,
                                int rank, int nranks, IssmDouble yts) {
    static_assert(sizeof(int) == sizeof(std::int32_t), "ISSM vertex IDs need 32-bit int");
    static_assert(sizeof(IssmDouble) == sizeof(double), "worker-v1 needs double state");
    const std::uint16_t one = 1;
    if (*reinterpret_cast<const std::uint8_t*>(&one) != 1) {
        throw std::runtime_error("worker-v1 field transport requires little endian");
    }
    char suffix[32] = {};
    std::snprintf(suffix, sizeof(suffix), ".rank%06d.icesee", rank);
    std::ofstream stream(prefix + suffix, std::ios::binary | std::ios::trunc);
    if (!stream) throw std::runtime_error("cannot open owned-field export");
    stream.write("ICEROW02", 8);
    write_scalar(stream, std::uint32_t(2));
    write_scalar(stream, std::uint32_t(rank));
    write_scalar(stream, std::uint32_t(nranks));
    write_scalar(stream, std::uint32_t(sizeof(kFields) / sizeof(kFields[0])));
    IssmDouble time = 0.0;
    model->parameters->FindParam(&time, TimeEnum);
    write_scalar(stream, double(time / yts));
    write_scalar(stream, double(yts));
    for (const OwnedField& field : kFields) {
        Vector<IssmDouble>* vector = NULL;
        GetVectorFromInputsx(&vector, model, field.input_enum, VertexPIdEnum);
        int global_size = 0;
        int local_size = 0;
        vector->GetSize(&global_size);
        vector->GetLocalSize(&local_size);
        IssmDouble* values = NULL;
        int* indices = NULL;
        vector->GetLocalVector(&values, &indices);
        char name[24] = {};
        std::strncpy(name, field.name, sizeof(name) - 1);
        stream.write(name, sizeof(name));
        write_scalar(stream, std::uint32_t(global_size));
        write_scalar(stream, std::uint32_t(local_size));
        if (local_size) {
            stream.write(reinterpret_cast<const char*>(indices),
                         sizeof(std::int32_t) * local_size);
            stream.write(reinterpret_cast<const char*>(values),
                         sizeof(double) * local_size);
        }
        xDelete<int>(indices);
        xDelete<IssmDouble>(values);
        delete vector;
    }
    stream.flush();
    if (!stream) throw std::runtime_error("owned-field export failed");
}

static std::string collective_command(int rank) {
    char line[256] = {};
    if (rank == 0) {
        if (!std::cin.getline(line, sizeof(line))) {
            std::strncpy(line, "STOP", sizeof(line) - 1);
        }
    }
    MPI_Bcast(line, sizeof(line), MPI_CHAR, 0, MPI_COMM_WORLD);
    return std::string(line);
}

static void set_string_parameter(FemModel* model, int field, const std::string& path) {
    std::vector<char> mutable_path(path.begin(), path.end());
    mutable_path.push_back('\0');
    model->parameters->AddObject(new StringParam(field, mutable_path.data()));
}

static std::string get_string_parameter(FemModel* model, int field) {
    char* value = NULL;
    model->parameters->FindParam(&value, field);
    const std::string path(value);
    xDelete<char>(value);
    return path;
}

static void require_supported(FemModel* model) {
    int checkpoint_frequency = 0;
    int amr_frequency = 0;
    int timestepping = 0;
    bool iscontrol = false;
    bool isautodiff = false;
    model->parameters->FindParam(&checkpoint_frequency, SettingsCheckpointFrequencyEnum);
    model->parameters->FindParam(&amr_frequency, TransientAmrFrequencyEnum);
    model->parameters->FindParam(&timestepping, TimesteppingTypeEnum);
    model->parameters->FindParam(&iscontrol, InversionIscontrolEnum);
    model->parameters->FindParam(&isautodiff, AutodiffIsautodiffEnum);
    if (checkpoint_frequency || amr_frequency || timestepping != FixedTimesteppingEnum ||
        iscontrol || isautodiff) {
        throw std::runtime_error(
            "worker-v1 requires fixed timestepping, no ISSM checkpoint/AMR/control/AD");
    }
}

static void advance(FemModel* model, IssmDouble target, IssmDouble finaltime,
                    IssmDouble yts) {
    IssmDouble time = 0.0;
    IssmDouble dt = 0.0;
    int step = 0;
    int output_frequency = 0;
    bool save_final_results = false;
    model->parameters->FindParam(&time, TimeEnum);
    model->parameters->FindParam(&step, StepEnum);
    model->parameters->FindParam(&dt, TimesteppingTimeStepEnum);
    model->parameters->FindParam(&output_frequency, SettingsOutputFrequencyEnum);
    model->parameters->FindParam(&save_final_results, SaveFinalResultsEnum);
    if (target < time - yts * 1e-12 || target > finaltime + yts * 1e-12) {
        throw std::runtime_error("advance target is outside the prepared time horizon");
    }
    if (std::abs(target - finaltime) <= yts * 1e-12) target = finaltime;
    if (output_frequency <= 0 || dt <= 0) {
        throw std::runtime_error("worker-v1 requires positive step and output frequency");
    }
    const IssmDouble steps = (target - time) / dt;
    if (std::abs(steps - std::round(steps)) > 1e-9) {
        throw std::runtime_error("worker-v1 advance target must be on the prepared fixed-step grid");
    }
    const IssmDouble prepared_dt = dt;
    while (time < target - yts * DBL_EPSILON) {
        IssmDouble step_dt = prepared_dt;
        if (time + step_dt > target) step_dt = target - time;
        model->parameters->SetParam(step_dt, TimesteppingTimeStepEnum);
        ++step;
        time += step_dt;
        model->parameters->SetParam(time, TimeEnum);
        model->parameters->SetParam(step, StepEnum);
        const bool save_results =
            step == 1 || step % output_frequency == 0 ||
            (save_final_results && time >= finaltime - yts * DBL_EPSILON);
        model->parameters->SetParam(save_results, SaveResultsEnum);
        transient_step(model);
        if (save_results) OutputResultsx(model);
    }
    model->parameters->SetParam(prepared_dt, TimesteppingTimeStepEnum);
}

int main(int argc, char** argv) {
    ExceptionTrapBegin();
    ISSM_MPI_Comm comm = EnvironmentInit(argc, argv);
    int rank = 0;
    int nranks = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);
    FemModel* model = new FemModel(argc, argv, comm);
    model->parameters->AddObject(new IntParam(IsSlcCouplingEnum, 0));
    const char* restart_path = std::getenv("ICESEE_ISSM_WORKER_RESTART");
    if (restart_path && restart_path[0]) {
        if (nranks != 1) throw std::runtime_error("worker-v1 restart currently requires one ISSM rank");
        const int paths[] = {RootPathEnum, InputFileNameEnum, ToolkitsFileNameEnum,
                             OutputFileNameEnum, LockFileNameEnum};
        std::vector<std::string> new_paths;
        for (const int field : paths) new_paths.push_back(get_string_parameter(model, field));
        std::ifstream checkpoint(restart_path, std::ios::binary | std::ios::ate);
        if (!checkpoint || checkpoint.tellg() <= 0) {
            throw std::runtime_error("native checkpoint is missing or empty");
        }
        set_string_parameter(model, RestartFileNameEnum, restart_path);
        model->Restart(1);
        for (std::size_t i = 0; i < new_paths.size(); ++i) {
            set_string_parameter(model, paths[i], new_paths[i]);
        }
        IssmDouble restored_time = 0.0;
        IssmDouble restored_yts = 0.0;
        model->parameters->FindParam(&restored_time, TimeEnum);
        model->parameters->FindParam(&restored_yts, ConstantsYtsEnum);
        if (rank == 0) std::cout << "ICESEE_ISSM_WORKER 1 RESTORED "
                                 << std::setprecision(17) << restored_time / restored_yts
                                 << std::endl;
    }
    require_supported(model);
    IssmDouble finaltime = 0.0;
    IssmDouble yts = 0.0;
    model->parameters->FindParam(&finaltime, TimesteppingFinalTimeEnum);
    model->parameters->FindParam(&yts, ConstantsYtsEnum);
    transient_precore(model);
    if (rank == 0) {
        std::cout << "ICESEE_ISSM_WORKER 1 READY" << std::endl;
    }
    for (;;) {
        const std::string line = collective_command(rank);
        if (line == "STOP") break;
        if (line.compare(0, 7, "EXPORT ") == 0) {
            export_owned_fields(model, line.substr(7), rank, nranks, yts);
            if (rank == 0) std::cout << "ICESEE_ISSM_WORKER 1 EXPORTED "
                                     << line.substr(7) << std::endl;
            continue;
        }
        if (line.compare(0, 17, "IMPORT_IDENTICAL ") == 0) {
            if (nranks != 1) throw std::runtime_error("worker-v1 import currently requires one ISSM rank");
            import_fields(model, line.substr(17), rank, nranks, yts, false);
            if (rank == 0) std::cout << "ICESEE_ISSM_WORKER 1 IMPORTED_IDENTICAL "
                                     << line.substr(17) << std::endl;
            continue;
        }
        if (line.compare(0, 16, "IMPORT_FRICTION ") == 0) {
            if (nranks != 1) throw std::runtime_error("worker-v1 import currently requires one ISSM rank");
            import_fields(model, line.substr(16), rank, nranks, yts, true);
            if (rank == 0) std::cout << "ICESEE_ISSM_WORKER 1 IMPORTED_FRICTION "
                                     << line.substr(16) << std::endl;
            continue;
        }
        if (line.compare(0, 11, "CHECKPOINT ") == 0) {
            if (nranks != 1) throw std::runtime_error("worker-v1 checkpoint currently requires one ISSM rank");
            const std::string path = line.substr(11);
            if (path.empty() || path[0] != '/') {
                throw std::runtime_error("worker-v1 checkpoint requires an absolute path");
            }
            set_string_parameter(model, RestartFileNameEnum, path);
            model->CheckPoint();
            if (rank == 0) std::cout << "ICESEE_ISSM_WORKER 1 CHECKPOINTED " << path << std::endl;
            continue;
        }
        if (line == "ADVANCE_FINAL") {
            advance(model, finaltime, finaltime, yts);
        } else if (line.compare(0, 8, "ADVANCE ") == 0) {
            std::istringstream input(line.substr(8));
            double target_years = 0.0;
            input >> target_years;
            if (!input || !std::isfinite(target_years)) {
                throw std::runtime_error("invalid ADVANCE physical time");
            }
            advance(model, target_years * yts, finaltime, yts);
        } else {
            throw std::runtime_error("unknown worker-v1 command");
        }
        IssmDouble time = 0.0;
        int step = 0;
        model->parameters->FindParam(&time, TimeEnum);
        model->parameters->FindParam(&step, StepEnum);
        if (rank == 0) {
            std::cout << "ICESEE_ISSM_WORKER 1 ADVANCED " << step << " "
                      << std::setprecision(17) << time / yts << std::endl;
        }
    }
    model->RequestedDependentsx();
    transient_postcore(model);
    OutputResultsx(model);
    model->CleanUp();
    delete model;
    EnvironmentFinalize();
    ExceptionTrapEnd();
    return 0;
}
