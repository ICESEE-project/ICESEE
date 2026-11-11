"""Early filter/capability checks; no model imports or filesystem mutation."""

def validate_filter_selection(kwargs):
    names = {n.upper(): n for n in ('EnKF','DEnKF','EnRSKF','EnTKF','LETKF')}
    raw = str(kwargs.get('filter_type', 'EnKF')).upper()
    if raw not in names:
        raise ValueError(f'Unknown filter_type {raw!r}; no fallback is permitted')
    kwargs['filter_type'] = names[raw]
    if raw != 'LETKF':
        return
    from ..parallelization.letkf_runtime import validate_letkf_config
    validate_letkf_config(kwargs)
    if int(kwargs.get('execution_mode', 0)) != 3:
        raise NotImplementedError('LETKF application dispatch currently requires Mode 3; use EnKF.letkf.analyze for the serial reference')
    if not kwargs.get('localization_flag', False):
        raise ValueError('LETKF application binding requires explicit localization_flag=true')
    radius = kwargs.get('localization_radius')
    import numpy as np
    if not isinstance(radius, (int,float)) or not np.isfinite(radius) or radius <= 0:
        raise ValueError('LETKF requires a positive physical localization_radius')
    if str(kwargs.get('model_name','')).lower() == 'issm':
        coordinates = kwargs.get('letkf_node_coordinates')
        source = kwargs.get('letkf_node_coordinates_source')
        if coordinates is None and source != 'mesh_idxy_0':
            raise NotImplementedError(
                'ISSM LETKF requires physical native nodal coordinates: supply '
                'letkf_node_coordinates or select letkf_node_coordinates_source=mesh_idxy_0'
            )
        if coordinates is not None and source is not None:
            raise ValueError('Choose one ISSM LETKF coordinate source')
    if kwargs.get('issm_forecast_backend', 'matlab') != 'matlab':
        raise NotImplementedError('Native ISSM backend is not qualified in this checkout; no MATLAB fallback')
    if 'enkf_observation_error_mode' in kwargs and str(kwargs['enkf_observation_error_mode']).lower() not in ('legacy_prior_anomalies',):
        raise ValueError('LETKF does not accept stochastic observation factor options')
