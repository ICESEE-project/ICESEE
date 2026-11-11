/* Persistent ISSM transient-step probe for the pinned PACE build.
 *
 * One FemModel and one MPI/PETSc environment remain live between versioned
 * commands. This first worker accepts advance and shutdown only. It refuses
 * features whose transient-core side effects are not reproduced here. Owned
 * field export/import and native checkpointing are separate F2 gates.
 */

#include <issm.h>

#include <mpi.h>

#include <cmath>
#include <cfloat>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

/* The pinned ISSM transient core exports this symbol but not its declaration. */
void transient_step(FemModel* femmodel);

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
    while (time < target - yts * DBL_EPSILON) {
        model->parameters->FindParam(&dt, TimesteppingTimeStepEnum);
        if (time + dt > target) dt = target - time;
        model->parameters->SetParam(dt, TimesteppingTimeStepEnum);
        ++step;
        time += dt;
        model->parameters->SetParam(time, TimeEnum);
        model->parameters->SetParam(step, StepEnum);
        const bool save_results =
            step == 1 || step % output_frequency == 0 ||
            (save_final_results && time >= finaltime - yts * DBL_EPSILON);
        model->parameters->SetParam(save_results, SaveResultsEnum);
        transient_step(model);
        if (save_results) OutputResultsx(model);
    }
}

int main(int argc, char** argv) {
    ExceptionTrapBegin();
    ISSM_MPI_Comm comm = EnvironmentInit(argc, argv);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    FemModel* model = new FemModel(argc, argv, comm);
    model->parameters->AddObject(new IntParam(IsSlcCouplingEnum, 0));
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
