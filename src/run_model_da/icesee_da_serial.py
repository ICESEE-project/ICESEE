# ==============================================================================
# @des: This file contains run functions for any model with data assimilation.
#       - contains different options of the EnKF data assimilation schemes.
# @date: 2024-11-4
# @author: Brian Kyanjo
# ==============================================================================

# ==== Imports ========================================================
from ICESEE.src.utils.timestep_contract import (
    TIME_GRID_CONTRACT, observation_is_due, observation_cycle_steps, completed_observations,
    prepare_timestep_contract, format_analysis_event,
)
import os
import sys
import gc # garbage collector to free up memory
import copy
import re
import time
import h5py
import numpy as np
from ICESEE.src.utils.process_noise import process_noise_coefficients
from tqdm import tqdm
import bigmpi4py as BM # BigMPI for large data transfer and communication
from mpi4py import MPI
from scipy.sparse import csr_matrix
from scipy.sparse import block_diag
from scipy.stats import multivariate_normal
from scipy.spatial import distance_matrix

# ==== ICESEE utility imports ========================================
from ICESEE.src.utils import tools, utils                                     # utility functions for the model
from ICESEE.src.utils.utils import UtilsFunctions
from ICESEE.src.EnKF.python_enkf.EnKF import EnsembleKalmanFilter as EnKF     # Ensemble Kalman Filter
from ICESEE.applications.supported_models import SupportedModels              # supported models for data assimilation routine
from ICESEE.src.utils.tools import icesee_get_index, save_all_data
from ICESEE.src.utils.performance import emit_performance_report, register_run_metadata
from ICESEE.src.EnKF._localization_inflation import  LocalizationInflationUtils
from ICESEE.src.EnKF._generate_synthetic_observations import generate_synthetic_observations
from ICESEE.src.EnKF._generate_true_wrong_state import generate_true_wrong_state
from ICESEE.src.EnKF._ensemble_initialization import ensemble_initialization
from ICESEE.src.utils.localization import prepare_random_field_coordinates, active_observation_std
from ICESEE.src.utils.icesee_context import normalize_execution_mode, normalize_icesee_kwargs
from ICESEE.src.run_model_da._error_generation import compute_Q_err_random_fields, \
                              compute_noise_random_fields, \
                              generate_pseudo_random_field_1d, \
                              generate_pseudo_random_field_2D, \
                              generate_enkf_field

# ======================== Run model with EnKF ========================
def icesee_model_data_assimilation_serial(**icesee_kwargs):
    """ General function to run any kind of model with the Ensemble Kalman Filter """

    icesee_kwargs = normalize_icesee_kwargs(icesee_kwargs)

    # print(f"icesee_kwargs: {icesee_kwargs}")

    # start the timer
    global_start_time = MPI.Wtime()

    # --- unpack the data assimilation arguments
    filter_type       = icesee_kwargs.get("filter_type", "EnKF")      # filter type
    model             = icesee_kwargs.get("model_name",None)          # model name
    normalize_execution_mode(icesee_kwargs, expected=0)
    analysis_backend  = str(icesee_kwargs.get("analysis_backend", "serial"))
    Q_err             = icesee_kwargs.get("Q_err",None)               # process noise
    commandlinerun    = icesee_kwargs.get("commandlinerun",None)      # run through the terminal
    Lx, Ly            = icesee_kwargs.get("Lx",1.0), icesee_kwargs.get("Ly",1.0)
    nx, ny            = icesee_kwargs.get("nx",1), icesee_kwargs.get("ny",1)
    b_in, b_out       = icesee_kwargs.get("b_in",0.0), icesee_kwargs.get("b_out",0.0)

    #  call the gaspari function and localization function
    localization = LocalizationInflationUtils(icesee_kwargs).localization
    gaspari_cohn = LocalizationInflationUtils(icesee_kwargs).gaspari_cohn

    parallel_manager = None

    # --- call curently supported model Class
    model_module = SupportedModels(model=model,verbose=icesee_kwargs.get('verbose')).call_model()

    # --- get the ensemble size
    # nd, Nens = ensemble_vec.shape
    nd = icesee_kwargs.get('nd', 3)
    Nens = icesee_kwargs["Nens"]
    size_world = 1
    rank_world = 0
    sub_rank = 0
    color = 0
    sub_size = 1
    rounds = 1
    start = 0
    stop = 0
    subcomm_size_min = 1
    comm_world = MPI.COMM_WORLD
    subcomm = None

    # pack the global communicator, the subcommunicator and other important parameters
    icesee_kwargs.update({"comm_world": comm_world, "subcomm": subcomm,
                            "rank_world": rank_world, "sub_rank": sub_rank,
                            "size_world": size_world, "sub_size": sub_size,
                            "rounds": rounds, "color": color,
                            "start": start, "stop": stop,
                            "subcomm_size_min": subcomm_size_min, "dim_list": [nd],
                            "model_module": model_module})

    # observed variables
    icesee_kwargs['observed_vars_params'] = (icesee_kwargs['observed_vars'] + icesee_kwargs['observed_params'])
    # exclude bed variables from observed variables
    all_observed = icesee_kwargs['observed_vars_params']
    icesee_kwargs['all_observed'] = all_observed

    _modelrun_datasets = icesee_kwargs.get("data_path") or "_modelrun_datasets"
    os.environ["ICESEE_RESULTS_DIR"] = str(_modelrun_datasets)
    from ICESEE.src.utils.observation_coverage import bind_experiment_identity
    bind_experiment_identity(icesee_kwargs)
    prepare_timestep_contract(MPI.COMM_WORLD, _modelrun_datasets, time_grid=icesee_kwargs.get("t"),
                              process_noise_normalization=icesee_kwargs.get("process_noise_normalization", "legacy_run_length"),
                              scientific_experiment_id=icesee_kwargs.get("scientific_experiment_id"))
    if rank_world == 0 and not os.path.exists(_modelrun_datasets):
        # cretate the directory
        os.makedirs(_modelrun_datasets, exist_ok=True)

    # --- file_names
    _true_nurged   = f'{ _modelrun_datasets}/true_nurged_states.h5'
    _synthetic_obs = f'{ _modelrun_datasets}/synthetic_obs.h5'

    # --update icesee_kwargs with the file names
    icesee_kwargs.update({"true_nurged_file": _true_nurged, "synthetic_obs_file": _synthetic_obs})

     # fetch model nprocs
    model_nprocs = icesee_kwargs.get("model_nprocs", 1)

    # set modeel_nprocs adaptively
    if icesee_kwargs.get('ICESEE_PERFORMANCE_TEST') or os.environ.get("ICESEE_PERFORMANCE_TEST"):
        total_cores = size_world * model_nprocs
    else:
        # Get total cores from SLURM environment (more reliable than os.cpu_count())
        try:
            total_cores = int(os.environ.get("SLURM_NTASKS", os.cpu_count()))
            slurm_nodes = int(os.environ.get("SLURM_JOB_NUM_NODES", 1))
        except ValueError:
            total_cores = os.cpu_count()  # Fallback if not in SLURM
            slurm_nodes = 1

    base_total_procs = size_world + (size_world * model_nprocs)  # MPI + MATLAB processes
    diff = total_cores - base_total_procs  # Available or deficit cores

    # Dynamic process allocation
    if rank_world == 0:
        # Prioritize rank 0: Allocate extra cores or handle deficit
        if diff >= 0:
            # Extra cores available: give rank 0 up to 2x model_nprocs or more
            extra_procs = min(diff, model_nprocs * 2)  # Cap at 2x base for safety
            effective_model_nprocs = model_nprocs + extra_procs
        else:
            # Deficit: Maintain base model_nprocs or slightly reduce
            effective_model_nprocs = max(1, model_nprocs + (diff // size_world))
    else:
        # Other ranks: Minimize MATLAB processes, ensure at least 1
        if diff >= 0:
            effective_model_nprocs = model_nprocs
        else:
            effective_model_nprocs = max(1, model_nprocs + (diff // size_world))

    # Ensure total processes don’t exceed cores
    total_matlab_procs = effective_model_nprocs if rank_world == 0 else effective_model_nprocs * (size_world - 1)
    total_procs = size_world + total_matlab_procs
    if total_procs > total_cores:
        # Scale down proportionally
        scale_factor = total_cores / total_procs
        effective_model_nprocs = max(1, np.floor(effective_model_nprocs * scale_factor))

    # update icesee_kwargs with the effective model_nprocs
    icesee_kwargs.update({'model_nprocs': effective_model_nprocs,
                         'total_cores': total_cores,
                         'base_total_procs': base_total_procs,
                         'model_module': model_module,
                         'vec_inputs_old': icesee_kwargs.get('vec_inputs'),
                        })

    #  --- Generate True and Nurged States -------------------------------------------------------------------
    # -- time generation of true state ----
    time_generation_true_and_wrong_state = time.time()
    # call the generate_true_wrong_state function
    icesee_kwargs = generate_true_wrong_state(**icesee_kwargs)
    # --- time generation of true state and nurged state ---
    time_generation_true_and_wrong_state = time.time() - time_generation_true_and_wrong_state


    # --- Generate the Synthetic ObservationsObservations ---------------------------------------------------
    # --- time generation of synthetic observations ---
    time_generation_synthetic_obs = time.time()
    # call the generate_synthetic_observations function
    icesee_kwargs =  generate_synthetic_observations(**icesee_kwargs)
    # --- time generation of synthetic observations ---
    time_generation_synthetic_obs = time.time() - time_generation_synthetic_obs

   # --- Initialize the ensemble ---------------------------------------------------
    Q_rho     = icesee_kwargs.get("Q_rho")
    len_scale = icesee_kwargs.get("length_scale")
    hdim  = icesee_kwargs["nd"] // icesee_kwargs["total_state_param_vars"]
    icesee_kwargs.update({"hdim": hdim, "Q_rho": Q_rho, "len_scale": len_scale})
    prepare_random_field_coordinates(icesee_kwargs, expected_nodes=hdim)

        # --- get the process noise --->
    if icesee_kwargs.get("use_random_fields", False):
        pos, gs_model, L_C = compute_Q_err_random_fields(hdim, icesee_kwargs["total_state_param_vars"], icesee_kwargs["sig_Q"], Q_rho, len_scale)
        icesee_kwargs.update({"pos": pos, "gs_model": gs_model, "L_C": L_C})

    # -- time ensemble initialization ---
    time_ensemble_initialization = time.time()
    # call the ensemble_initialization function
    if icesee_kwargs.get("initialize_ensemble", True):
        icesee_kwargs, ensemble_vec, time_init_noise_generation, \
        time_init_ensemble_mean_computation, time_init_file_writing, \
        shape_ens,ensemble_bg,  ensemble_vec_mean, ensemble_vec_full = ensemble_initialization(**icesee_kwargs)
    else:
        time_init_noise_generation = 0.0
        time_init_ensemble_mean_computation = 0.0
        time_init_file_writing = 0.0
        with h5py.File(_modelrun_datasets + '/icesee_ensemble_data.h5', 'r') as f:
            ensemble_vec = f['ensemble'][:, :, 0]
    # --- time ensemble initialization ---
    time_ensemble_initialization = time.time() - time_ensemble_initialization

    # --- get the ensemble size
    nd, Nens = ensemble_vec.shape
    module_nprocs = icesee_kwargs.get("model_nprocs", 1)

    # --- hdim based on nd or global_shape ---
    if icesee_kwargs["even_distribution"] or (icesee_kwargs["default_run"] and size_world <= icesee_kwargs["Nens"]):
        if icesee_kwargs["joint_estimation"] or icesee_kwargs["localization_flag"]:
            hdim = nd // icesee_kwargs["total_state_param_vars"]
        else:
            hdim = nd // icesee_kwargs["num_state_vars"]
    else:
        if icesee_kwargs["joint_estimation"] or icesee_kwargs["localization_flag"]:
            hdim = icesee_kwargs["global_shape"] // icesee_kwargs["total_state_param_vars"]
        else:
            hdim = icesee_kwargs["global_shape"] // icesee_kwargs["num_state_vars"]

    state_block_size = hdim * icesee_kwargs["num_state_vars"]

    # --- compute the process noise covariance matrix ---
    # check if scalar or matrix
    if isinstance(icesee_kwargs["sig_Q"], float):
        nd = hdim*icesee_kwargs["total_state_param_vars"]
        # icesee_kwargs["nd"] = nd
        Q_err = np.eye(nd) * icesee_kwargs["sig_Q"] ** 2
    else:
        nd = hdim*icesee_kwargs["total_state_param_vars"]
        # icesee_kwargs["nd"] = nd
        # Q_err = np.diag(icesee_kwargs["sig_Q"] ** 2)
        Q_err = np.zeros((nd,nd))
        # for i, sig in enumerate(icesee_kwargs["sig_Q"]):
        #     start_idx = i *hdim
        #     end_idx = start_idx + hdim
            # Q_err[start_idx:end_idx,start_idx:end_idx] = np.eye(hdim) * sig ** 2

        # with h5py.File(_synthetic_obs, 'r') as f:
        #     error_R = f['error_R'][:]
        #     Cov_obs = np.cov(error_R)
        #  --- get the observation noise ---
        # pos_obs, gs_model_obs, L_C_obs = compute_Q_err_random_fields(hdim, icesee_kwargs["total_state_param_vars"], icesee_kwargs["sig_obs"], Q_rho, len_scale) #TODO:will start from here

    # save the process noise to the icesee_kwargs dictionary
    icesee_kwargs.update({"Q_err": Q_err})


    # --- Define filter flags
    EnKF_flag   = re.match(r"\AEnKF\Z", filter_type, re.IGNORECASE)
    DEnKF_flag  = re.match(r"\ADEnKF\Z", filter_type, re.IGNORECASE)
    EnRSKF_flag = re.match(r"\AEnRSKF\Z", filter_type, re.IGNORECASE)
    EnTKF_flag  = re.match(r"\AEnTKF\Z", filter_type, re.IGNORECASE)

    # get the grid points
    if icesee_kwargs.get("localization_flag", False):
        #  for both localization and joint estimation
        # - apply Gaspari-Cohn localization to only state variables [h,u,v] in [h,u,v,smb]
        # - for parameters eg. smb and others, don't apply localization
        # if icesee_kwargs["joint_estimation"]:
        # get state variables indices
        num_state_vars = icesee_kwargs["num_state_vars"]
        num_params = icesee_kwargs["num_param_vars"]
        # get the the inital smb
        # smb_init = ensemble_vec[num_state_vars*hdim:,:]
        inflation_factor = icesee_kwargs["inflation_factor"] #TODO: store this, for localization debuging

        if True:
            # --- call the localization function (with adaptive localization) ---
            state_size = icesee_kwargs["total_state_param_vars"]*hdim
            adaptive_localization = False
            if not adaptive_localization:
                x_points = np.linspace(0, Lx, nx+1)
                y_points = np.linspace(0, Ly, ny+1)
                grid_x, grid_y = np.meshgrid(x_points, y_points)

                grid_points = np.vstack((grid_x.ravel(), grid_y.ravel())).T

                # Adjust grid if n_points != nx * ny (interpolating for 425 points)
                n_points = hdim
                missing_rows = n_points - grid_points.shape[0]
                if missing_rows > 0:
                    last_row = grid_points[-1]  # Get the last available row
                    extrapolated_rows = np.tile(last_row, (missing_rows, 1))  # Repeat last row
                    grid_points = np.vstack([grid_points, extrapolated_rows])  # Append extrapolated rows

                dist_matrix = distance_matrix(grid_points, grid_points)

                # Normalize distance matrix
                L = 2654
                r_matrix = dist_matrix / L
            else:
                loc_matrix = localization(Lx,Ly,nx, ny, hdim, icesee_kwargs["total_state_param_vars"], Nens, state_size)


    # --- Initialize the EnKF class ---
    EnKFclass = EnKF(parameters=icesee_kwargs, parallel_manager=parallel_manager, analysis_backend=analysis_backend)

    # tqdm progress bar
    # Initialize progress bar on the root process
    nt = icesee_kwargs.get("nt", icesee_kwargs["nt"])
    print(f"[ICESEE] Launching {model} with data assimilation using the {filter_type} filter across {size_world} MPI ranks.")
    pbar = tqdm(
        total=nt,
        desc=f"[ICESEE] Assimilation progress ({size_world} ranks)",
        position=0,
        leave=True,
        dynamic_ncols=True
    )

    # ==== Time loop =======================================================================================
    # --- timing intializations
    time_forecast_step = 0.0
    time_analysis_step = 0.0
    time_forecast_noise_generation = 0.0
    time_forecast_file_writing = 0.0
    time_analysis_file_writing = 0.0
    time_forecast_ensemble_mean_generation = 0.0
    time_analysis_ensemble_mean_generation = 0.0

    dt = float(icesee_kwargs["dt"])
    n = int(icesee_kwargs["nt"])
    alpha, rho, tau = process_noise_coefficients(icesee_kwargs)
    params_analysis_0 = np.zeros((2, Nens))
    km = 0

    # Per-member AR(1) process-noise state now lives on EnKFclass itself
    # (self._process_noise_state, one column per ensemble member) rather
    # than being generated once here and threaded through icesee_kwargs --
    # that single shared/unreseeded vector was the root cause of Mode 0's
    # process noise repeating deterministically and chaining across
    # ensemble members. See EnsembleKalmanFilter.forecast_step's "serial"
    # branch in src/EnKF/python_enkf/EnKF.py.

    from ICESEE.src.utils.observation_coverage import prepare_availability
    observation_available = prepare_availability(icesee_kwargs, _synthetic_obs)
    analysis_events_this_run = 0

    for k in range(icesee_kwargs.get("nt",icesee_kwargs["nt"])):

        icesee_kwargs.update({"k": k, "km":km, "alpha": alpha, "rho": rho, "tau": tau, "dt": dt,"n": n})
        icesee_kwargs.update({"generate_enkf_field": generate_enkf_field}) #save the function to generate the enkf field

        input_file = f"{_modelrun_datasets}/icesee_ensemble_data.h5"
        with h5py.File(input_file, "r") as f:
            ensemble_vec = f["ensemble"][:,:,k]

        # -------------- Forecast step
        _time_forecast_step = MPI.Wtime()
        ensemble_vec = EnKFclass.forecast_step(ensemble_vec, \
                                            model_module.forecast_step_single, \
                                             **icesee_kwargs)
        time_forecast_step += MPI.Wtime() - _time_forecast_step

        #  compute the ensemble mean
        _time_forecast_file_writing = MPI.Wtime()
        with h5py.File(input_file, "a") as f:
            f["ensemble"][:,:,k+1] = ensemble_vec
            _time_forecast_ensemble_mean = MPI.Wtime()
            f["ensemble_mean"][:,k+1] = np.mean(ensemble_vec, axis=1)
            time_forecast_ensemble_mean_generation += MPI.Wtime() - _time_forecast_ensemble_mean
        time_forecast_file_writing += MPI.Wtime() - _time_forecast_file_writing

        # -------------- Analysis step
        # generate Observation schedule
        obs_t, ind_m, m_obs = UtilsFunctions(
            icesee_kwargs=icesee_kwargs,
            ensemble=ensemble_vec,
        ).generate_observation_schedule(**icesee_kwargs)
        icesee_kwargs.update({"number_obs_instants": m_obs, 'obs_index': ind_m})
        icesee_kwargs.update({"m_obs": m_obs, "obs_t": obs_t, "obs_index": ind_m})
        if observation_is_due(k, km, ind_m[:m_obs]) and not observation_available[km]:
            km += 1
            icesee_kwargs["km"] = km
        if observation_is_due(k, km, ind_m[:m_obs]):
            _time_analysis_step = MPI.Wtime()

            # read the ensemble mean from file
            with h5py.File(input_file, "r") as f:
                ensemble_vec_mean = f["ensemble_mean"][:,k+1]

            # Compute the model covariance
            diff = ensemble_vec - np.tile(ensemble_vec_mean.reshape(-1,1),Nens)
            if EnKF_flag or DEnKF_flag:
                Cov_model = 1/(Nens-1) * diff @ diff.T
            elif EnRSKF_flag or EnTKF_flag:
                Cov_model = 1/(Nens-1) * diff

            # --- localization ---
            if icesee_kwargs["localization_flag"]:
                if not adaptive_localization:
                    if hasattr(model_module, "localization_function") and callable(model_module.localization_function):
                        loc_matrix = model_module.localization_function(**icesee_kwargs)
                    else:
                        # call the gahpari-cohn localization function
                        loc_matrix_spatial = gaspari_cohn(r_matrix)

                        # expand to full state space
                        loc_matrix = np.empty_like(Cov_model)
                        for var_i in range(icesee_kwargs["total_state_param_vars"]):
                            for var_j in range(icesee_kwargs["total_state_param_vars"]):
                                start_i, start_j = var_i * hdim, var_j * hdim
                                loc_matrix[start_i:start_i+hdim, start_j:start_j+hdim] = loc_matrix_spatial

                        # apply the localization matrix
                        # Cov_model = loc_matrix * Cov_model

                Cov_model = loc_matrix * Cov_model

                # # inflate the top-left (smb h) and bottom-right (h smb) blocks of the covariance matrix
                # state_block_size = num_state_vars*hdim
                # h_smb_block = Cov_model[:hdim,state_block_size:]
                # smb_h_block = Cov_model[state_block_size:,:hdim]

                # # apply the inflation factor
                # icesee_kwargs["inflation_factor"] = 1.2
                # smb_h_block = UtilsFunctions(icesee_kwargs, smb_h_block).inflate_ensemble(in_place=True)
                # h_smb_block = UtilsFunctions(icesee_kwargs, h_smb_block).inflate_ensemble(in_place=True)

                # # update the covariance matrix
                # Cov_model[:hdim,state_block_size:] = h_smb_block
                # Cov_model[state_block_size:,:hdim] = smb_h_block

            # check if icesee_kwargs["sig_obs"] is a scalar
            if isinstance(icesee_kwargs["sig_obs"], (int, float)):
                icesee_kwargs["sig_obs"] = np.ones(icesee_kwargs.get("nt",icesee_kwargs["nt"])+1) * icesee_kwargs["sig_obs"]

            # get synthetic observations if they exist
            with h5py.File(_synthetic_obs, 'r') as f:
                hu_obs  = f['hu_obs'][:]
                icesee_kwargs['hu_obs_loaded'] = hu_obs
                icesee_kwargs['error_R'] = f['R'][:]


            # print(f"R matrix: {R.shape},  cov shape: {Cov_model.shape}")
            # choose between user-defined functions or default functions
            # Obs = model_module.Obs_fun(hu_obs[:,km]) or UtilsFunctions(icesee_kwargs, ensemble_vec).Obs_fun(hu_obs[:,km])
            # JObs = model_module.JObs_fun(nd) or UtilsFunctions(icesee_kwargs, ensemble_vec).JObs_fun
            # analysis  = EnKF(Observation_vec=  UtilsFunctions(icesee_kwargs, ensemble_vec).Obs_fun(hu_obs[:,km]),
            #                 Cov_obs=R, \
            #                 Cov_model= Cov_model, \
            #                 Observation_function=UtilsFunctions(icesee_kwargs, ensemble_vec).Obs_fun, \
            #                 Obs_Jacobian=UtilsFunctions(icesee_kwargs, ensemble_vec).JObs_fun, \
            #                 parameters=  icesee_kwargs,\

            # Create default functions object once
            utils = UtilsFunctions(
                icesee_kwargs=icesee_kwargs,
                ensemble=ensemble_vec,
            )

            if hasattr(model_module, "Cov_Obs_fun") and callable(model_module.Cov_Obs_fun):
                R = model_module.Cov_Obs_fun(sig_obs=icesee_kwargs["sig_obs"][0],  nd=nd, icesee_kwargs=icesee_kwargs)
                # print(f"R.shape from model module: {R.shape}")
            else:
                # m_obs counts observation times, not observed state rows.
                observation_rows = utils.JObs_indices(nd)
                sigma = active_observation_std(icesee_kwargs, km, observation_rows)
                R = np.diag(sigma**2)

            # --- Select Obs_fun ---
            if hasattr(model_module, "Obs_fun") and callable(model_module.Obs_fun):
                Obs_fun = model_module.Obs_fun
            else:
                Obs_fun = utils.Obs_fun

            # --- Select JObs_fun ---
            if hasattr(model_module, "JObs_fun") and callable(model_module.JObs_fun):
                JObs_fun = model_module.JObs_fun
            else:
                JObs_fun = utils.JObs_fun

            # --- Evaluate observation vector for this time step ---
            Obs_vec = Obs_fun(hu_obs[:, km], km=km) if Obs_fun == utils.Obs_fun else Obs_fun(hu_obs[:, km])

            # --- EnKF Analysis ---
            analysis = EnKF(
                Observation_vec      = Obs_vec,
                Cov_obs              = R,
                Cov_model            = Cov_model,
                Observation_function = Obs_fun,   # pass function handle
                Obs_Jacobian         = JObs_fun,  # pass function handle
                parameters           = icesee_kwargs,
                analysis_backend     = analysis_backend
            )

            # Compute the analysis ensemble
            if EnKF_flag:
                ensemble_vec = analysis.EnKF_Analysis(ensemble_vec)
            elif DEnKF_flag:
                ensemble_vec = analysis.DEnKF_Analysis(ensemble_vec)
            elif EnRSKF_flag:
                ensemble_vec = analysis.EnRSKF_Analysis(ensemble_vec)
            elif EnTKF_flag:
                ensemble_vec = analysis.EnTKF_Analysis(ensemble_vec)
            else:
                raise ValueError("Filter type not supported")

            # model updates after analysis if any
            if hasattr(model_module, "post_analysis_update") and callable(model_module.post_analysis_update):
                icesee_kwargs, ensemble_vec = model_module.post_analysis_update(ensemble_vec, **icesee_kwargs)
            else:
                pass # no post analysis updates present

            # save the ensemble mean after analysis
            _time_analysis_file_writing = MPI.Wtime()
            with h5py.File(input_file, "a") as f:
                _time_analysis_ensemble_mean = MPI.Wtime()
                f["ensemble_mean"][:,k+1] = np.mean(ensemble_vec, axis=1)
                time_analysis_ensemble_mean_generation += MPI.Wtime() - _time_analysis_ensemble_mean
            time_analysis_file_writing += MPI.Wtime() - _time_analysis_file_writing

            # update the ensemble with observations instants
            if 0 == 0:
                print(format_analysis_event(k, km, icesee_kwargs), flush=True)
            km += 1
            analysis_events_this_run += 1

            # inflate the ensemble
            # ensemble_vec = UtilsFunctions(icesee_kwargs, ensemble_vec).inflate_ensemble(in_place=True)
            # ensemble_vec = LocalizationInflationUtils(icesee_kwargs, ensemble_vec).inflate_ensemble(in_place=True)
            # ensemble_vec = UtilsFunctions(icesee_kwargs, ensemble_vec)._inflate_ensemble()

            time_analysis_step += MPI.Wtime() - _time_analysis_step

        # Save the ensemble
        _time_analysis_file_writing_final = MPI.Wtime()
        with h5py.File(input_file, "a") as f:
            f["ensemble"][:,:,k+1] = ensemble_vec
        time_analysis_file_writing += MPI.Wtime() - _time_analysis_file_writing_final

        # update the progress bar
        if rank_world == 0:
            pbar.update(1)

    # close the progress bar
    if rank_world == 0:
        pbar.close()
    # comm_world.Barrier()

    save_all_data(
        icesee_kwargs,
        data_path=_modelrun_datasets,
        nofilter=True,
        t=icesee_kwargs["t"],
        b_io=np.array([b_in, b_out]),
        Lxy=np.array([Lx, Ly]),
        nxy=np.array([nx, ny]),
        obs_max_time=np.array([icesee_kwargs["obs_max_time"]]),
        obs_index=icesee_kwargs["obs_index"],
        run_mode=np.array([icesee_kwargs["execution_flag"]]),
    )

    # ─────────────────────────────────────────────────────────────
    #  End Timer and Aggregate Elapsed Time Across Processors
    # ─────────────────────────────────────────────────────────────
    # --total elapsed time
    global_end_time = MPI.Wtime()
    global_elapsed_time = global_end_time - global_start_time
    # Reduce elapsed time across all processors (sum across ranks); a no-op
    # reduction for mode 0's single process, but keeps the aggregation
    # identical to modes 1/2 so the same display utility can be reused.
    total_elapsed_time = comm_world.allreduce(global_elapsed_time, op=MPI.SUM)
    total_wall_time = comm_world.allreduce(global_elapsed_time, op=MPI.MAX)

    # -- timing true and wrong state generation
    true_wrong_time = comm_world.allreduce(time_generation_true_and_wrong_state, op=MPI.MAX)

    # -- timing ensemble initialization
    ensemble_init_time = comm_world.allreduce(time_ensemble_initialization, op=MPI.MAX)

    # -- timing forecast step
    forecast_step_time = comm_world.allreduce(time_forecast_step, op=MPI.MAX)

    # -- timing forecast noise generation
    forecast_noise_time = comm_world.allreduce(time_forecast_noise_generation, op=MPI.MAX)

    # -- timing analysis step
    analysis_step_time = comm_world.allreduce(time_analysis_step, op=MPI.MAX)

    # -- total assimilation time = ensemble init + forecast step + analysis step
    assimilation_time = ensemble_init_time + forecast_step_time + analysis_step_time

    # --- time forecast file writing ---
    forecast_file_time = comm_world.allreduce(time_forecast_file_writing, op=MPI.MAX)

    # --- time analysis file writing ---
    analysis_file_time = comm_world.allreduce(time_analysis_file_writing, op=MPI.MAX)

    # total file writing time initialization file writing + forecast file writing + analysis file writing
    init_file_time = comm_world.allreduce(time_init_file_writing, op=MPI.MAX)
    total_file_time = init_file_time + forecast_file_time + analysis_file_time

    time_analysis_ensemble_mean = comm_world.allreduce(time_analysis_ensemble_mean_generation, op=MPI.MAX)
    time_forecast_ensemble_mean = comm_world.allreduce(time_forecast_ensemble_mean_generation, op=MPI.MAX)
    time_init_ensemble_mean = comm_world.allreduce(time_init_ensemble_mean_computation, op=MPI.MAX)

    # Display elapsed time on rank 0
    comm_world.Barrier()

    register_run_metadata(
        execution_mode=icesee_kwargs.get("execution_mode"),
        model=icesee_kwargs.get("model_name"),
        ensemble_size=icesee_kwargs.get("Nens"),
        forecast_steps=icesee_kwargs.get("nt"),
        analysis_events=analysis_events_this_run,
    )
    emit_performance_report(
        comm_world,
        elapsed_s=global_elapsed_time,
        phases={
            "true_wrong_state": time_generation_true_and_wrong_state,
            "observation_generation": time_generation_synthetic_obs,
            "ensemble_init": time_ensemble_initialization,
            "forecast_step": time_forecast_step,
            "analysis_step": time_analysis_step,
            "init_file_io": time_init_file_writing,
            "forecast_file_io": time_forecast_file_writing,
            "analysis_file_io": time_analysis_file_writing,
            "forecast_noise": time_forecast_noise_generation,
            "init_ensemble_mean": time_init_ensemble_mean_computation,
            "forecast_ensemble_mean": time_forecast_ensemble_mean_generation,
            "analysis_ensemble_mean": time_analysis_ensemble_mean_generation,
        },
        counts={"forecast_step": icesee_kwargs.get("nt"), "analysis_step": analysis_events_this_run},
        output_dir=_modelrun_datasets,
    )
