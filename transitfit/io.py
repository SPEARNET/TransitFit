'''
Module to deal with all the reading in of inputs, as well as printing final results to terminal
'''

import numpy as np
import pandas as pd
from .priorinfo import PriorInfo, _prior_info_defaults, setup_priors
import dynesty
import csv
import os
import warnings
from ._utils import validate_variable_key, AU_to_host_radii
from .lightcurve import LightCurve
import batman
import os
from ._limb_darkening_handler import LimbDarkeningHandler

#############################################################
#                         PRIORS                            #
#############################################################
def check_valid_ldc_params(limb_dark, _params_found):
    if limb_dark == 'linear':
        allowed_params = {'u0'}
    if limb_dark in ['quadratic','squareroot', 'power2']:
            allowed_params = {'u0', 'u1'}
    if limb_dark == 'nonlinear':
            allowed_params = {'u0', 'u1', 'u2', 'u3'}

    invalid_params = [param for param in _params_found if param not in allowed_params]
    missing_params = [param for param in allowed_params if param not in _params_found]

    if invalid_params:
        raise ValueError(f"Invalid parameters found for {limb_dark} limb darkening: {invalid_params}")
    if missing_params:
        raise ValueError(f"Missing required parameters for {limb_dark} limb darkening: {missing_params}")


def process_ldc_priors(priors_list,limb_dark,ld_fit_method='custom'):
    """Handles the processing of LDC priors whenever required.

    Args:
        priors_list (list): list of priors

    Returns:
        list: list of priors with LDCs processed
    """
    LDH=LimbDarkeningHandler(limb_dark)
    u_params = ['u0', 'u1', 'u2', 'u3']
    _params_found = []
    u_values = {}

    # Collect u values and errors by filter index
    for entry in priors_list:
        param, dist, input_a, input_b, filter_index = entry
        if param in u_params:
            if param not in _params_found:
                _params_found.append(param)

            if filter_index not in u_values:
                u_values[filter_index] = {}
            if dist.lower() == 'uniform':
                # Convert the uniform range to a (centre, half-width) pair
                u_values[filter_index][param] = ((input_a+ input_b)/2, (input_b - input_a)/2)
            else:
                u_values[filter_index][param] = (input_a, input_b)
    if len(_params_found) == 0:
        return priors_list
    
    check_valid_ldc_params(limb_dark, _params_found)

    # Use the canonical order u0, u1, ... so that q indices do not depend on
    # the order the rows appear in the priors file
    _params_found = [param for param in u_params if param in _params_found]
    
    # Convert u values to q values
    q_values = {}
    for filter_index, u_dict in u_values.items():
        u = [u_dict.get(param, (0, 0))[0] for param in _params_found]
        u_err = [u_dict.get(param, (0, 0))[1] for param in _params_found]
        q, q_err = LDH.convert_utoq_with_errors(u, u_err)
        q_values[filter_index] = (q, q_err)

    # Create new priors list with q values
    new_priors_list = []
    for entry in priors_list:
        param, dist, input_a, input_b, filter_index = entry
        if param in _params_found and filter_index in q_values:
            q, q_err = q_values[filter_index]
            q_param_index = _params_found.index(param)
            if ld_fit_method =='off':
                new_entry = [f'q{q_param_index}', 'fixed', q[q_param_index], q_err[q_param_index], filter_index]
            else:
                new_entry = [f'q{q_param_index}', 'gaussian', q[q_param_index], q_err[q_param_index], filter_index]
                
            new_priors_list.append(new_entry)
        else:
            new_priors_list.append(entry)

    return np.array(new_priors_list, dtype=object)

def _epochs_with_data(lightcurves):
    '''
    Returns the sorted epoch indices which have at least one light curve.
    '''
    epochs = set()
    for li in np.ndindex(lightcurves.shape):
        if lightcurves[li] is not None:
            epochs.add(li[2])
    return sorted(epochs)

def _first_value(priors_dict, key, default=0):
    '''
    Returns Input_A for key from priors_dict, or default if the key was not
    given or is NaN. Used for parameters, such as the period derivatives,
    which may be fixed in the priors file.
    '''
    if key not in priors_dict:
        return default
    value = priors_dict[key][0]
    try:
        if pd.isna(value):
            return default
    except (TypeError, ValueError):
        pass
    return value

def prepare_priors_list(priors_list, limb_dark='quadratic', ld_fit_method='independent'):
    '''
    Handles the limb darkening rows of a priors list before it is parsed.

    LDC rows (u or q) are only used for the 'off' and 'custom' ld_fit_methods,
    so they are dropped otherwise. For 'off' and 'custom', u values are
    converted to q.

    Parameters
    ----------
    priors_list : pd.DataFrame or array_like, shape (X, 5)
        Rows of [key, mode, input A, input B, filter index]

    Returns
    -------
    priors_list : np.array, shape (X, 5)
    '''
    if not isinstance(priors_list, pd.DataFrame):
        priors_list = pd.DataFrame([list(r) for r in priors_list],
                                   columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter'])
    parameter_col = priors_list.columns[0]

    # Parameters u0 and u1 are used only when fitting limb darkening coefficients from user defined custom priors.
    if ld_fit_method not in ['off','custom']:
        priors_list = priors_list.drop(priors_list[priors_list[parameter_col].isin(['u0', 'u1','u2','u3','u4','q0', 'q1','q2','q3','q4'])].index)
    priors_list = priors_list.values

    if ld_fit_method in ['off','custom']:
        priors_list=process_ldc_priors(priors_list,limb_dark, ld_fit_method=ld_fit_method)

    return priors_list

_A_UNIT_ALIASES = {
    'auto': 'auto',
    'au': 'AU',
    'host_radii': 'host_radii',
    'host radii': 'host_radii',
    'host_radius': 'host_radii',
    'r*': 'host_radii',
    'rstar': 'host_radii',
    'r_star': 'host_radii',
}


def validate_a_unit(a_unit, host_radius=None):
    '''
    Checks the unit given for the semi-major axis prior and returns it in
    canonical form ('auto', 'AU' or 'host_radii').

    Raises ValueError for an unknown unit, or if the unit is 'AU' and no host
    radius is available for the conversion.
    '''
    key = str(a_unit).strip().lower()
    if key not in _A_UNIT_ALIASES:
        raise ValueError(f"a_unit must be 'auto', 'AU' or 'host_radii', not {a_unit!r}")
    a_unit = _A_UNIT_ALIASES[key]
    if a_unit == 'AU' and host_radius is None:
        raise ValueError("a_unit='AU' needs host_r so that the 'a' prior can "
                         "be converted from AU to host radii")
    return a_unit


def _a_prior_centre(row):
    '''The central value of an 'a' prior row [key, mode, A, B, ...]'''
    mode = str(row[1]).strip().lower()
    if mode == 'uniform':
        return 0.5 * (float(row[2]) + float(row[3]))
    return float(row[2])


def resolve_a_unit(priors_list, host_radius, a_unit='auto'):
    '''
    Works out the unit of the semi-major axis ('a') prior.

    With ``a_unit='auto'`` (the default) the unit is inferred: without a host
    radius the prior must be in host radii. With a host radius, a prior whose
    central value (mean, fixed value or the middle of a uniform range) is
    below 1 is taken to be in AU, since a/R* < 1 would put the planet inside
    the star; otherwise it is taken to be in host radii. A warning says which
    was chosen, so that it can be made explicit with ``a_unit``.

    In v4.3.0 and earlier, passing a host radius always meant the prior was treated
    as AU, so an a/R* prior of e.g. 11.4 became a/R* ~ 2500 without warning.

    Returns
    -------
    a_unit : str
        'AU' or 'host_radii'
    '''
    a_unit = validate_a_unit(a_unit, host_radius)
    if a_unit != 'auto':
        return a_unit
    if host_radius is None:
        return 'host_radii'

    def is_a(key):
        try:
            return validate_variable_key(str(key)) == 'a'
        except KeyError:
            # Not for us to complain about unknown keys here
            return False

    a_rows = [row for row in priors_list if is_a(row[0])]
    if not a_rows:
        return 'host_radii'

    centre = _a_prior_centre(a_rows[0])
    if centre < 1:
        a_unit = 'AU'
        converted = AU_to_host_radii(centre, host_radius)
        detail = (f"is below 1, so it is taken to be in AU and converted to "
                  f"host radii using host_r={host_radius} R_sun "
                  f"(a/R* ~ {converted:.4g})")
    else:
        a_unit = 'host_radii'
        detail = (f"is at least 1, so it is taken to be a/R* (host radii) and "
                  f"is not converted; host_r={host_radius} R_sun is only used "
                  f"to report a in AU in the results")
    warnings.warn(
        f"host_r was given and the 'a' prior centre ({centre:.4g}) {detail}. "
        "Pass a_unit='AU' or a_unit='host_radii' to run_retrieval to make "
        "this explicit and silence this warning.",
        UserWarning, stacklevel=2)
    return a_unit


def read_priors_file(path, n_telescopes, n_filters, n_epochs,
                     limb_dark='quadratic', filter_indices=None, folded=False,
                     folded_P=None, folded_t0=None, host_radius=None,
                     allow_ttv=None, lightcurves=None, suppress_warnings=False, 
                     error_scaling=False,
                     ld_fit_method='independent',
                     fit_ttv_taylor=False,
                     a_unit='auto',
                     ):
    '''
    If given a csv file containing priors, will produce a PriorInfo object
    based off the given values

    Parameters
    ----------
    path : str
        Path to .csv file containing the priors.

        Columns should me in the order
        --------------------------------------------------------
        |  key  |   mode  |  input_A  |   input_B   |  filter  |
        --------------------------------------------------------

        The available modes and the expected values of inputs A and B are:

        - 'uniform': input A should be lower limit, input B should be upper
                     limit
        - 'gaussian': input_A should be mean, input_B should be standard
                      deviation.
        - 'fixed': input_A should be the fixed value. input_B is not used and
                   should be left blank.

    n_telescopes : int
        The number of different telescopes being used. Required so that
        simultaneous observations from different observatories can be used by
        TransitFit
    n_filters : int
        The number of different filters being used
    n_epochs : int
        The number of different epochs being used
    limb_dark : str, optional
        The model of limb darkening you want to use. Accepted are
            - linear
            - quadratic
            - squareroot
            - power2
            - nonlinear
        Default is quadratic
    filter_indices : array_like, optional
        If provided, will only initialise fitting for parameters which are
        relevant to the filter indices given. Note that this will result in
        a difference between the filter indices used at the top, user level and
        those used within this PriorInfo
    folded : bool, optional
        If True, will not initialise P or t0 from the priors list. Instead will
        use folded_P and folded_t0 to set fixed values. Default is False
    folded_P : float, optional
        Required if folded is True. This is the period that the light curves
        are folded to
    folded_t0 : float, optional
        Required if folded is True. This is the t0 that the light curves are
        folded to
    host_radius : float, optional
        The host radius in Solar radii. Needed if the orbital separation prior
        is given in AU; see ``a_unit``.
    a_unit : {'auto', 'AU', 'host_radii'}, optional
        The unit of the 'a' prior. 'AU' converts it to host radii using
        host_radius, 'host_radii' leaves it alone. 'auto' (default) infers it,
        see :func:`resolve_a_unit`.

    Notes
    -----
    Detrending currently cannot be initialised in the prior file. It will be
    available as a kwarg in the pipeline function
    '''
    priors_list = prepare_priors_list(pd.read_csv(path), limb_dark, ld_fit_method)

    return parse_priors_list(priors_list, n_telescopes, n_filters, n_epochs, limb_dark, filter_indices, folded, folded_P, folded_t0, host_radius, allow_ttv, lightcurves, suppress_warnings, error_scaling, fit_ttv_taylor,ld_fit_method, a_unit=a_unit)

def parse_priors_list(priors_list, n_telescopes, n_filters,
                      n_epochs, ld_model, filter_indices=None, folded=False,
                      folded_P=None, folded_t0=None, host_radius=None,
                      allow_ttv=False, lightcurves=None, suppress_warnings=False,
                      error_scaling=False,fit_ttv_taylor=False,ld_fit_method='independent',
                      a_unit='auto'):
    '''
    Parses a list of priors to produce a PriorInfo with all fitting parameters
    initialised.

    Parameters
    ----------
    priors_list : array_like, shape(X, 5)
        A list of prior information for each variable to be fitted. Can also
        set fixed values by setting the low and high values to `None` or
        `np.nan`. Each row should be of the form
        [key, mode, input A, input B, filter index]
    n_telescopes : int
        The number of different telescopes being used. Required so that
        simultaneous observations from different observatories can be used by
        TransitFit
    n_filters : int
        The number of different filters being used
    n_epochs : int
        The number of different epochs being used
    ld_model : str
        The limb darkening model to use
    filter_indices : array_like, optional
        If provided, will only initialise fitting for parameters which are
        relevant to the filter indices given. Note that this will result in
        a difference between the filter indices used at the top, user level and
        those used within this PriorInfo
    folded : bool, optional
        If True, will not initialise P or t0 from the priors list. Instead will
        use folded_P and folded_t0 to set fixed values. Default is False
    folded_P : float, optional
        Required if folded is True. This is the period that the light curves
        are folded to
    folded_t0 : float, optional
        Required if folded is True. This is the t0 that the light curves are
        folded to
    host_radius : float, optional
        The host radius in Solar radii. Needed if the orbital separation prior
        is given in AU; see ``a_unit``.
    a_unit : {'auto', 'AU', 'host_radii'}, optional
        The unit of the 'a' prior. 'AU' converts it to host radii using
        host_radius, 'host_radii' leaves it alone. 'auto' (default) infers it,
        see :func:`resolve_a_unit`. The unit used is stored on the returned
        PriorInfo as ``a_unit``.

    Returns
    -------
    priors : PriorInfo
        The fully initialised PriorInfo which can then be used in fitting.
    '''
    if folded:
        if folded_P is None:
            raise ValueError('folded_P must be provided for folded prior mode')
        if folded_t0 is None:
            raise ValueError('folded_t0 must be provided for folded prior mode')

    if allow_ttv and lightcurves is None:
        raise ValueError('lightcurves must be provided if allow_ttv is True')

    # Work on a copy of the rows. The rows are edited below (key
    # validation, AU to host radii), and the same priors list is parsed many
    # times by the Retriever, so editing the caller's rows in place would
    # repeat those conversions on every call.
    priors_list = [list(row) for row in priors_list]

    a_unit = resolve_a_unit(priors_list, host_radius, a_unit)

    # Make a dictionary of the defaults
    priors_dict = {}

    if filter_indices is None:
        # We will use all filters
        filter_indices = np.arange(n_filters)

    rp_count = 0
    q_count={
        "q0":-1,
        "q1":-1,
        "q2":-1,
        "q3":-1,
            }
    used_filters = []
    #print(priors_dict)
    for row in priors_list:
        # First check the key and correct if possible
        row[0] = validate_variable_key(row[0])
      
        if row[0]=='ecc' and np.isnan(row[2]):
            row[2] = 0.0
        if row[0]=='w' and np.isnan(row[2]):
            row[2] = 90.0

        # Now add to the priors_dict
        if row[0] in ['rp']:
            # We have to deal with extracting particular filters

            if row[-1] in filter_indices:
                priors_dict[row[0]] = np.append(row[2:-1], rp_count)
                rp_count += 1
                used_filters.append(row[-1])
        
        elif ld_fit_method in ['off','custom'] and row[0] in ['q0','q1','q2','q3']:
            q_count[row[0]]+=1
            
            if row[-1] in filter_indices:
                priors_dict[row[0]]=np.append(row[2:-1],q_count[row[0]])

        else:
            if row[0] == 'a' and a_unit == 'AU':
                # Convert the inputs to host radius units. Both the uniform
                # limits and the gaussian mean and width scale linearly.
                row[2] = AU_to_host_radii(row[2], host_radius)
                if row[3] is not None:
                    row[3] = AU_to_host_radii(row[3], host_radius)

            priors_dict[row[0]] = row[2:]
    #print(priors_dict)
    #breakpoint()
    # We  have to convert between the global filter indexing and an
    # internal filter indexing here.
    filter_conversion = {ai : i for i, ai in enumerate(used_filters)}
    # Each key is the global value, and converts to the internal value.

    ##############################
    # Make the default PriorInfo #
    ##############################

    # Need to check if any variables are missing from the default prior
    for key in _prior_info_defaults:
        if key not in priors_dict:
            # Has not been specified in the priors list
            priors_dict[key] = [_prior_info_defaults[key]]

    # Update priors_dict values if using folded curves
    if folded:
        #
        priors_dict['P'] = [folded_P]
        priors_dict['t0'] = [folded_t0]

    # Now make the basic PriorInfo
    priors = setup_priors(priors_dict['P'][0],
                          priors_dict['t0'][0],
                          priors_dict['a'][0],
                          priors_dict['rp'][0],
                          priors_dict['inc'][0],
                          priors_dict['ecc'][0],
                          priors_dict['w'][0],
                          ld_model, n_telescopes, n_filters, n_epochs,
                          priors_dict['q0'][0],
                          priors_dict['q1'][0],
                          priors_dict['q2'][0],
                          priors_dict['q3'][0],
                          allow_ttv, lightcurves, error_scaling,fit_ttv_taylor,
                          _first_value(priors_dict, 'p_prime'),
                          _first_value(priors_dict, 'p_dprime'))
    ##########################
    # Initialise the fitting #
    ##########################
    q_arrays={
        "q0":[],
        "q1":[],
        "q2":[],
        "q3":[],
            }
    fixed_radius=[]
    for ri, row in enumerate(priors_list):
        key, mode, inputA, inputB, filt = row
        mode = mode.strip()

        if pd.notna(filt) and filt not in filter_indices:
            # Skip this parameter since it's not in the filters we are
            # interested in
            pass

        else:
            # Convert the filter index
            try:
                filt = filter_conversion[filt]
            except KeyError:
                if pd.isna(filt):
                    # This was excepted because filt was not specified
                    filt = None
                else: raise

            # Note: 'a' has already been converted to host radii in the loop
            # above, so inputA and inputB are in host radii here.

            if key in ['P', 't0'] and folded:
                # Skip P and t0 for folded mode - we aren't fitting them
                pass

            elif key in ['P'] and allow_ttv:
                # We can't fit period if we are using ttv mode - skip it
                if not suppress_warnings:
                    print("WARNING: Ignoring P fitting due to ttv mode. It is recommended to specify P as 'Fixed' in the input file, else TransitFit will default to the value given with Input A.")
                pass

            elif mode.lower() in ['fixed', 'f', 'constant', 'c']:
                # Not being fitted. Default value was specified.
                if ld_fit_method in ['off','custom'] and key in ['q0','q1','q2','q3']:
                    q_arrays[key].append([inputA])
                elif key in ['rp']:
                    fixed_radius.append([inputA])
                else:    
                    pass

            elif ld_fit_method == 'custom' and key in ['q0','q1','q2','q3']:
                # Fitting of custom LDCs is set up by
                # PriorInfo.fit_custom_limb_darkening. Adding them here as
                # well would duplicate the dimensions.
                pass

            elif mode.lower() in ['uniform', 'unif', 'u']:
                # Uniform fitting
                if key in ['t0'] and allow_ttv:
                    # t0 is only epoch dependent, so add one fitting
                    # parameter per epoch that has data. Adding one per
                    # light curve would give duplicate dimensions which only
                    # sample the prior.
                    for ei in _epochs_with_data(lightcurves):
                        priors.add_uniform_fit_param(key, inputA, inputB, 0, 0, ei)
                else:
                    priors.add_uniform_fit_param(key, inputA, inputB, filter_idx=filt)

            elif mode.lower() in ['gaussian', 'gauss', 'normal', 'norm', 'g']:
                # Gaussian fitting
                if key in ['t0'] and allow_ttv:
                    # t0 is only epoch dependent, so add one fitting
                    # parameter per epoch that has data. Adding one per
                    # light curve would give duplicate dimensions which only
                    # sample the prior.
                    for ei in _epochs_with_data(lightcurves):
                        priors.add_gaussian_fit_param(key, inputA, inputB, 0, 0, ei)
                else:
                    priors.add_gaussian_fit_param(key, inputA, inputB, filter_idx=filt)

            else:
                raise ValueError('Unrecognised fiting mode {} in input row {}. Must be any of "uniform", "gaussian", or "fixed"'.format(mode, ri))
    if fixed_radius:
        _arr=np.array([fixed_radius])
        if _arr.size>0:
            #priors.priors['rp'].default_value = _arr
            priors.priors['rp'].array = _arr
            priors.priors['rp']._set_type_fixed_radius()

    if ld_fit_method in ['off','custom']:    
        for key in q_arrays:
            _arr=np.array([q_arrays[key]])
            if _arr.size>0:
                #priors.priors[key].default_value = _arr
                priors.priors[key].array = _arr
                priors.priors[key]._set_type_fixed_ldc()
    # Record the unit the 'a' prior was given in, so callers can reuse it
    priors.a_unit = a_unit

    return priors

#############################################################
#                       DATA FILES                          #
#############################################################
def read_input_file(path, skiprows=0):
    '''
    Reads in a file with listed inputs and produces data arrays for use in
    retrieval.

    Parameters
    ----------
    path : str
        The path to the .csv file with the paths to input parameters and
        their telescope, filter, epoch, and detrending indices.

        Columns should be in the order
        ------------------------------------------------------------
        |  path  |  telescope  |  filter  |  epoch  |  detrending  |
        ------------------------------------------------------------

    Returns
    -------
    lightcurves  : np.array of `LightCurve`s, shape (n_telescopes, n_filters, n_epochs)
        The data loaded and stored as an array of LightCurves
    detrending_index_array : array_like, shape (n_telescopes, n_filters, n_epochs)
        The detrending indices for each lightcurve
    '''
    info = pd.read_csv(path).values

    data_path_array, detrending_index_array = parse_data_path_list(info)

    lightcurves = read_data_path_array(data_path_array, skiprows=skiprows)

    return lightcurves, detrending_index_array

def _read_data_csv(path, usecols=None):
    '''
    Given a path to a csv with columns [time, flux, errors], will get
    all the data in a way which can be used by the Retriever

    '''
    # Read in with pandas
    data = pd.read_csv(path, usecols=usecols)

    # Extract the arrays
    times, flux, errors = data.values.T

    non_nan = np.invert(np.any(pd.isna(data.values.T), axis=0))

    return times[non_nan], flux[non_nan], errors[non_nan]

def _read_data_txt(path, skiprows=0, usecols=None, delimiter=None):
    '''
    Reads a txt data file with columns time, flux, error.

    After skipping skiprows lines, a single non-numeric header line is
    detected and skipped automatically, so files with and without a header
    are both read without losing any data. Columns may be separated by any
    whitespace unless a delimiter is given. Rows containing NaNs are removed.
    '''
    with open(path) as f:
        lines = f.readlines()[skiprows:]

    # Skip blank lines at the top, then check whether the first line is a
    # header
    while lines and not lines[0].strip():
        lines = lines[1:]
    if lines:
        try:
            [float(v) for v in lines[0].replace(',', ' ').split()]
        except ValueError:
            lines = lines[1:]

    data = np.loadtxt(lines, usecols=usecols, delimiter=delimiter, ndmin=2)
    times, flux, errors = data.T[:3]
    non_nan = np.invert(np.any(np.isnan(data[:, :3]), axis=1))
    return times[non_nan], flux[non_nan], errors[non_nan]

def read_data_file(path, skiprows=0, folder=None, usecols=None, delimiter=None):
    '''
    Reads a file in, assuming that it is either a:
        .csv
        .txt
    with columns in the order time, depth, errors. Note that TransitFit assumes
    BJD times.

    Parameters
    ----------
    path : str
        Full path to the file to be loaded
    skiprows : int, optional
        Number of rows to skip in reading txt file (to avoid headers)
    folder : str or None, optional
        If not None, this folder will be prepended to all the paths. Default is
        None.
    usecols : int or sequence, optional
        Which columns to read, with 0 being the first. For example,
        ``usecols = (1,4,5)`` will extract the 2nd, 5th and 6th columns.
        These should be given in the order time, flux, uncertainty
        The default, None, results in all columns being read.

    Returns
    -------
    times : np.array
        The times of the data series
    flux : np.array
        The flux
    error : np.array
        The uncertainty on the flux
    '''
    if folder is None:
        folder = ''

    if path[-4:] == '.csv':
        times, flux, errors = _read_data_csv(os.path.join(folder, path), usecols)
    elif path[-4:] == '.txt':
        times, flux, errors = _read_data_txt(os.path.join(folder, path), skiprows, usecols)
    else:
        raise ValueError(f'Data files must be .csv or .txt, not {path[-4:]}')

    return times, flux, errors

def read_data_path_array(data_path_array, skiprows=0):
    '''
    If passed an array of paths, will read in to produce an array of
    `LightCurve`s

    Parameters
    ----------
    data_path_array : array_like, shape (n_telescopes, n_filters, n_epochs)
        Array with paths to data to load

    Returns
    -------
    lightcurves  : np.array of `LightCurve`s, shape (n_telescopes, n_filters, n_epochs)
        The data loaded and stored as an array of LightCurves
    '''
    data_path_array = np.array(data_path_array)

    n_telescopes = data_path_array.shape[0]
    n_filters = data_path_array.shape[1]
    n_epochs = data_path_array.shape[2]

    lightcurves = np.full((data_path_array.shape), None, object)

    for i in np.ndindex(lightcurves.shape):
        if data_path_array[i] is not None:
            times, flux, errors = read_data_file(data_path_array[i], skiprows)

            lightcurves[i] = LightCurve(times, flux, errors, i[0], i[1], i[2])

    return lightcurves

def parse_data_path_list(data_path_list):
    '''
    Parses a list of paths to data files and places them into an array which
    can be passed to read_data_file_array

    Parameters
    ----------
    data_path_list : array_like, shape (n_light_curves, 5)
        The list of paths. Each row should contain
        [data path, telescope idx, filter idx, epoch idx, detrending idx]

    Returns
    -------
    data_path_array : array_like, shape (num_filters, num_epochs, num_telescopes)
        The paths inserted into an array which can be used by TransitFit
    detrending_index_array : array_like, shape (num_filters, num_epochs, num_telescopes)
        The array of detrending model indices for each light curve
    '''
    data_path_list = np.array(data_path_list, dtype=object)

    if data_path_list.ndim == 1:
        data_path_list = np.array([data_path_list])

    # Work out how many epochs and filters we have
    n_telescopes = data_path_list[:,1].max() + 1
    n_filters = data_path_list[:,2].max() + 1
    n_epochs = data_path_list[:,3].max() + 1

    n_detrending_models = data_path_list[:,4].max() + 1

    # Initialise a blank array, filling it with None.
    data_path_array = np.full((n_telescopes, n_filters, n_epochs), None, object)
    detrending_index_array = np.full((n_telescopes, n_filters, n_epochs), None, object)
    column_array = np.full((n_telescopes, n_filters, n_epochs), None, object)

    # Populate the blank array
    for row in data_path_list:
        p, i, j, k, l = row
        data_path_array[i, j, k] = p
        detrending_index_array[i, j, k] = l

    return data_path_array, detrending_index_array

#############################################################
#                         FILTERS                           #
#############################################################
def parse_filter_list(filter_list, delimiter=None, unit='nanometers'):
    '''
    Parses a list of filter information into a usable form for the `'filters'`
    argument in PriorInfo.fit_limb_darkening.

    Parameters
    ----------
    filter_list : array_like, shape (n_filters, 3)
        The information on the filters. Each row should contain
        [filter_index, low wavelength/file path, high wavelength]
        The filter indices should refer to the indices used in the priors file.
        Wavelengths should be in nm.
    delimiter : str, optional
        The delimiter used in filter profile files. Default is None, which
        automatically detects using csv.Sniffer

    Returns
    -------
    filter_info : np.array, shape (n_filters, 2)
        The filter information pass to PriorInfo.fit_limb_darkening.
    '''
    filter_list = np.array(filter_list, dtype=object)

    # How many filters are there?
    n_filters = int(filter_list[:,0].max() + 1)

    # Make a blank array to populate with the filter limits
    filter_info = np.zeros((n_filters, 2), object)

    if not len(filter_list) == n_filters:
        raise ValueError(f'Filter indices run 0 to {n_filters - 1} but {len(filter_list)} filters were given. Each filter index must appear exactly once.')

    # Now populate! Rows are placed by their filter index, so they do not
    # need to be sorted in the input.
    for row in filter_list:
        fidx, input_A, input_B = row
        i = int(fidx)

        # Check if path, name, or limits are provided:
        try:
            input_A = float(input_A)
            input_B = float(input_B)
            limits_provided=True
        except:
            limits_provided=False

        if limits_provided:
            # box limits provided
            filter_info[i] = input_A, input_B
        else:
            # Get either the path from input or replace path for provided filters
            # Use a separate variable for this file's unit, so the unit of a
            # built-in filter does not carry over to the files after it.
            path, file_unit = get_filter_path(row[1], unit)
            # Load in the filter profile
            # sep=None asks pandas to sniff the delimiter, which only the
            # python engine can do. pandas < 3 switched engine silently (with
            # a ParserWarning); pandas >= 3 raises instead.
            engine = 'python' if delimiter is None else None
            filter_profile = pd.read_csv(path, sep=delimiter, dtype=float,
                                         engine=engine).values.T

            # Since filter wavelengths need to be in nm, we should convert them
            # from angstroms if necessary:
            if file_unit.lower() in ['nm', 'nanometers']:
                factor = 1
            elif file_unit.lower() in ['angstroms', 'angstrom', 'a']:
                factor = 0.1
            elif file_unit.lower() in ['m','meters','metres']:
                factor = 1e9
            else:
                raise ValueError(f'Unrecognised unit {file_unit} given for filter profiles. TransitFit can only recognise "m", "nm", or "angstroms".')
            filter_info[i,0] = filter_profile[0] * factor
            filter_info[i,1] = filter_profile[1]

    return filter_info

def read_filter_info(path, delimiter=None, unit='nanometers'):
    '''
    Reads in information on the filters from .csv file and puts them in a
    format which can be passed to the ``filters`` argument in
    PriorInfo.fit_limb_darkening.

    Parameters
    ----------
    path : str
        Path to the .csv file containing the information on the filters. This
        file should have three columns:

        -------------------------------------------------
        |   filter_idx  |   low_wl_or_path  |   high_wl |
        -------------------------------------------------

        Filters can either be specified as uniform between low_wl and high_wl,
        or a full profile can be passed through a file. Filter profile files
        must be two columns, giving wavelength and transmission fraction in
        range [0,1].
        The filter indices should refer to the indices used in the priors file.
        All wavelengths should be in nm.

    delimiter : str, optional
        The delimiter used in filter profile files. Default is None, which
        automatically detects using csv.Sniffer

    Returns
    -------
    filter_info : np.array, shape (n_filters, 2)
        The filter information pass to PriorInfo.fit_limb_darkening.

    '''

    info = pd.read_csv(path).values

    return parse_filter_list(info, delimiter)

def get_filter_path(input_str, unit):
    '''
    Checks if a path or name of a default provided filter is given.

    Parameters
    ----------
    input : str
        The input string from the filter file input

    Returns
    -------
    path : str
        The path to the relevant filter
    '''
    input_str = input_str.strip()

    if os.path.exists(input_str):
        return input_str, unit

    filter_folder = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
    # Johnson UBVRI
    if input_str == 'U':
        return os.path.join(filter_folder, 'filters/JohnsonU.csv'), 'angstroms'
    if input_str == 'B':
        return os.path.join(filter_folder, 'filters/JohnsonB.csv'), 'angstroms'
    if input_str == 'V':
        return os.path.join(filter_folder, 'filters/JohnsonV.csv'), 'angstroms'
    if input_str == 'R':
        return os.path.join(filter_folder, 'filters/CousinsR.csv'), 'angstroms'
    if input_str == 'I':
        return os.path.join(filter_folder, 'filters/CousinsI.csv'), 'angstroms'

    # SDSS filters:
    if input_str == 'g':
        return os.path.join(filter_folder, 'filters/SLOAN_g.csv'), 'angstroms'
    if input_str == 'g_prime':
        return os.path.join(filter_folder, 'filters/SLOAN_gprime.csv'), 'angstroms'
    if input_str == 'i':
        return os.path.join(filter_folder, 'filters/SLOAN_i.csv'), 'angstroms'
    if input_str == 'i_prime':
        return os.path.join(filter_folder, 'filters/SLOAN_iprime.csv'), 'angstroms'
    if input_str == 'r':
        return os.path.join(filter_folder, 'filters/SLOAN_r.csv'), 'angstroms'
    if input_str == 'r_prime':
        return os.path.join(filter_folder, 'filters/SLOAN_rprime.csv'), 'angstroms'
    if input_str == 'u':
        return os.path.join(filter_folder, 'filters/SLOAN_u.csv'), 'angstroms'
    if input_str == 'u_prime':
        return os.path.join(filter_folder, 'filters/SLOAN_uprime.csv'), 'angstroms'
    if input_str == 'z':
        return os.path.join(filter_folder, 'filters/SLOAN_z.csv'), 'angstroms'
    if input_str == 'z_prime':
        return os.path.join(filter_folder, 'filters/SLOAN_zprime.csv'), 'angstroms'

    # Kepler and TESS
    if input_str.lower() == 'kepler':
        return os.path.join(filter_folder, 'filters/Kepler.csv'), 'angstroms'
    if input_str.lower() == 'tess':
        return os.path.join(filter_folder, 'filters/TESS.csv'), 'angstroms'


    raise ValueError(f'Unable to convert "{input_str}" into a path to a filter file')


#############################################################
#                         OUTPUTS                           #
#############################################################
def print_results(results, priorinfo, n_dof):
    '''
    Prints the results nicely to terminal

    Parameters
    ----------
    results : dynesty.results.Results
        The Dynesty results object, but must also have weights, cov and
        uncertainties as entries.
    priorinfo : transitfit.priorinfo.PriorInfo
        The PriorInfo object
    '''
    best = results.samples[np.argmax(results.logl)]

    print('\nBest fit results:')

    # We need to print out the results. Loop over each fitted
    for i, param_info in enumerate(priorinfo.fitting_params):
        param, tidx, fidx, eidx = param_info
        if not (param in priorinfo.limb_dark_coeffs and priorinfo.ld_fit_method == 'single'):
            if param in priorinfo.limb_dark_coeffs:
                # We need to convert the LDCs
                LDC_index = int(param[-1])
                LDC_vals = best[i - LDC_index : i + len(priorinfo.limb_dark_coeffs) - LDC_index]
                LDC_uncs = results.uncertainties[i - LDC_index : i + len(priorinfo.limb_dark_coeffs) - LDC_index]
                value = LDC_vals[LDC_index]
                unc = LDC_uncs[LDC_index]

            else:
                value = round(best[i], 6)
                unc = round(results.uncertainties[i], 6)

            if param in ['rp']:
                param = param +'_{}:\t'.format(int(fidx))
            #elif param in ['t0']:
            #    param = param +'_{}'.format(int(priorinfo._epoch_idx[i]))
            elif (param in priorinfo.detrending_coeffs + ['norm']) or (param in['t0'] and priorinfo.allow_ttv):
                param = param + '_t{}_f{}_e{}:'.format(int(tidx),int(fidx), int(eidx))
            elif param in priorinfo.limb_dark_coeffs and priorinfo.ld_fit_method in ['independent', 'coupled','custom']:
                # All the LD coeffs are fitted separately and will write out
                param = param +'_{}:\t'.format(int(fidx))
            else:
                param += ':\t'
            print('{}\t {} ± {}'.format(param, value, unc))

    # Deal with 'single' fitting LD param mode
    if priorinfo.ld_fit_method == 'single':
        # We've only fitted one wavelengths' LD coeffs:
        # Estimate the rest of the limb darkening values and write.

        # Get the fitted values in a usable format
        best_single_ld = np.zeros(len(priorinfo.limb_dark_coeffs))
        single_uncertainty = np.zeros(len(priorinfo.limb_dark_coeffs))

        for i, ui in enumerate(priorinfo.limb_dark_coeffs):
            x = np.where(np.array(priorinfo.fitting_params) == ui)[0]
            best_single_ld[i] = best[x]
            single_uncertainty[i] = results.uncertainties[x]

        # Now do the estimation
        best_ld_params = priorinfo.ld_handler.ldtk_estimate(best_single_ld)

        # We estimate the errors by using the ratios
        estim_errors = priorinfo.ld_handler.ldtk_estimate(single_uncertainty)

        # Loop through each filter and write out the values
        for i, fi in enumerate(best_ld_params):
            for j, qj in enumerate(priorinfo.limb_dark_coeffs):
                param = qj + '_{}:\t'.format(i)
                value = round(fi[j], 6)
                unc = round(estim_errors[i, j], 6)

                print('{}\t {} ± {}'.format(param, value, unc))

    # ln L = -chi2/2 (see LikelihoodCalculator.find_likelihood)
    best_chi2 = - 2 * results.logl.max()

    print('chi2:\t\t {}'.format(round(best_chi2, 5)))
    print('red chi2:\t {}'.format(round(best_chi2/n_dof, 5)))

def save_final_light_curves(lightcurves, priorinfo, results,
                            folder='./final_light_curves', folded=False):
    '''
    Applies detrending and normalisation to each light curve and saves to .csv

    Parameters
    ----------
    lightcurves : array_like, shape (n_telescopes, n_filters, n_epochs)
        An array of LightCurves. If no data exists for a point in the array
        then the entry should be `None`.
    priorinfo : transitfit.priorinfo.PriorInfo
        The PriorInfo object
    results : dynesty.results.Results
        The Dynesty results object, but must also have weights, cov and
        uncertainties as entries.
    folder : str, optional
        The folder to save the files to. Default is './final_light_curves'
    folded : bool, optional
        If True, will assume that the lightcurves provided are folded and
        will change the filenames accordingly. Default is False
    '''
    # Get the best values
    best = results.samples[np.argmax(results.logl)]
    best_dict = priorinfo._interpret_param_array(best)

    # Get the array of detrending coeffs:
    if priorinfo.detrend:
        # We need to combine the detrending coeff arrays into one
        # Each entry should be a list containing all the detrending
        # coefficients to trial.
        d = np.full(lightcurves.shape, None, object)

        for i in np.ndindex(d.shape):
            for coeff in np.ravel(priorinfo.detrending_coeffs):
                if best_dict[coeff][i] is not None:
                    if d[i] is None:
                        d[i] = [best_dict[coeff][i]]
                    else:
                        d[i].append(best_dict[coeff][i])

    os.makedirs(folder, exist_ok=True)

    # Loop over each light curve and apply detrending and normalisation
    for i in np.ndindex(lightcurves.shape):
        if lightcurves[i] is not None:

            telescope_idx = lightcurves[i].telescope_idx
            filter_idx = lightcurves[i].filter_idx
            epoch_idx = lightcurves[i].epoch_idx

            # Calculate the detrended light curve
            norm = best_dict['norm'][i]

            if priorinfo.detrend:
                detrended_flux, detrended_errors = lightcurves[i].detrend_flux(d[i], norm)
            else:
                detrended_flux, detrended_errors = lightcurves[i].detrend_flux(None, norm)

            # Calculate the value of the best fit light curve at the same times
            # First we set up the parameters
            params = batman.TransitParams()
            params.t0 = best_dict['t0'][i]
            params.per = best_dict['P'][i]
            params.rp = best_dict['rp'][i]
            params.a = best_dict['a'][i]
            params.inc = best_dict['inc'][i]
            params.ecc = best_dict['ecc'][i]
            params.w = best_dict['w'][i]
            params.limb_dark = priorinfo.limb_dark

            if priorinfo.fit_ld:
                best_q = np.array([best_dict[key][i] for key in priorinfo.limb_dark_coeffs])
            else:
                q = np.array([priorinfo.priors[key][i] for key in priorinfo.limb_dark_coeffs])
                for j in np.ndindex(q.shape):
                    q[j] = q[j]
                best_q = q

            # Convert from q to u
            params.u = priorinfo.ld_handler.convert_qtou(*best_q)

            m_sample_times = batman.TransitModel(params, lightcurves[i].times)
            time_wise_best_curve = m_sample_times.light_curve(params)

            # Calculate phase for each point in the curve
            phase = lightcurves[i].get_phases(best_dict['t0'][i], best_dict['P'][i])

            write_dict = []
            for j, tj in enumerate(lightcurves[i].times):
                write_dict.append({'Time' : tj,
                                   'Phase' : phase[j],
                                   'Normalised flux' : detrended_flux[j],
                                   'Uncertainty' : detrended_errors[j],
                                   'Best fit curve' : time_wise_best_curve[j]})

            if folded:
                fname = 'filter_{}_FOLDED.csv'.format(filter_idx)
            else:
                fname = 't{}_f{}_e{}_detrended.csv'.format(telescope_idx, filter_idx, epoch_idx)

            with open(os.path.join(folder, fname), 'w') as f:
                columns = ['Time', 'Phase', 'Normalised flux', 'Uncertainty', 'Best fit curve']
                writer = csv.DictWriter(f, columns)
                writer.writeheader()
                writer.writerows(write_dict)
