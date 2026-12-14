"""
    SOUNDERPY BUFKIT DATA

    Purpose of module:

    Load and parse BUFKIT model forecast profiles (GFS, NAM, NAM Nest, RAP, HRRR, and RRFS) into
    SounderPy `clean_data` dictionaries: the latest runs from Penn State, archived runs from the
    Iowa Environmental Mesonet, and NCEP's own BUFR soundings from NOMADS (decoded by ncep_bufr.py)
    when the RRFS, HRRR, or RAP file is missing or behind. Called by spy.get_bufkit_data().

    Docs:
        BUFKIT data:      https://sounderpy.app/docs/reference/gettingdata.html#model-forecast-data-bufkit-profiles
        BUFKIT sites:     https://sounderpy.app/docs/reference/gettingdata.html#available-bufkit-sites
        BUFKIT tutorial:  https://sounderpy.app/docs/tutorials/data_sources.html#bufkit-forecast-profiles

    References:
        Penn State BUFKIT data: https://www.meteo.psu.edu/bufkit/ (latest BUFKIT runs)
        Iowa Environmental Mesonet BUFKIT archive: https://mtarchive.geol.iastate.edu/ (archived BUFKIT
            runs)
        NCEP NOMADS: https://nomads.ncep.noaa.gov/ (RRFS, HRRR, and RAP BUFR soundings)
        Benjamin, S. G., and Coauthors, 2016: A North American hourly assimilation and model forecast cycle:
            The Rapid Refresh. Mon. Wea. Rev., 144, 1669-1694, https://doi.org/10.1175/MWR-D-15-0242.1 (RAP)
        Dowell, D. C., and Coauthors, 2022: The High-Resolution Rapid Refresh (HRRR): An hourly updating
            convection-allowing forecast model. Part I: Motivation and system description. Wea. Forecasting,
            37, 1371-1395, https://doi.org/10.1175/WAF-D-21-0151.1 (HRRR)

    (C) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2024, 2026
"""

from datetime import datetime, timedelta
from urllib.request import urlopen
from urllib.error import HTTPError, URLError
import warnings
import time
import pandas as pd
import numpy as np
import metpy.calc as mpcalc
from metpy.units import units

from ..calc import *
from . import ncep_bufr
from ..utils import find_station

# seconds to wait on the PSU / IEM BUFKIT servers before giving up...
BUFKIT_TIMEOUT = 10
# ...and for the models NCEP NOMADS can serve instead (HRRR, RAP, RRFS), where waiting on a server that
# isn't answering only delays the backup
BUFKIT_BACKUP_TIMEOUT = 3


#######################
# BUFKIT MODEL FORECAST DATA
#########################################################################
# a lowest model level within this many meters of the ground is the surface level itself (GFS files)
BUFKIT_SFC_SAME_LEVEL_M = 2
# the surface pressure may be at most this far (hPa) above the lowest model level's pressure
BUFKIT_SFC_MAX_DP = 15


def _bufkit_number(token):
    # float from a BUFKIT value; NaN when missing (-9999) or unreadable
    try:
        value = float(token.strip("'"))
    except ValueError:
        return np.nan
    return np.nan if value <= -9000 else value


def _bufkit_surface_table(buf_file):
    # the hourly surface table at the end of a BUFKIT file: {'YYMMDD/HHMM': {column: value}},
    # with the model's surface pressure (PRES), 2 m temperature & dewpoint (T2MS, TD2M), 10 m wind
    # (UWND, VWND; m/s), precipitation, clouds, etc. Missing values are NaN. {} when there is no table
    start = next((i for i, line in enumerate(buf_file) if 'YYMMDD/HHMM' in line), None)
    if start is None:
        return {}
    tokens = ' '.join(buf_file[start:]).split()
    # the column names end where the first row (a station number) begins
    n_cols = next((i for i, token in enumerate(tokens) if not np.isnan(_bufkit_number(token))), len(tokens))
    headers, values = tokens[:n_cols], tokens[n_cols:]
    table = {}
    for i in range(0, len(values) - n_cols + 1, n_cols):
        row = dict(zip(headers, values[i:i + n_cols]))
        if '/' not in row.get('YYMMDD/HHMM', ''):
            break
        table[row['YYMMDD/HHMM'].strip("'")] = {name: _bufkit_number(value) for name, value in row.items()
                                                 if name not in ('STN', 'YYMMDD/HHMM')}
    return table


def _bufkit_site_elevation(buf_file):
    # the model's terrain height at the site (SELV, m), or None
    for line in buf_file:
        if 'SELV = ' in line:
            value = _bufkit_number(line.split('SELV = ')[1].split()[0])
            return None if np.isnan(value) else value
    return None


def _bufkit_run_time(buf_file):
    # model run time from the first 'TIME = ' line of a BUFKIT file
    for line in buf_file:
        if 'TIME = ' in line:
            return datetime.strptime(line[line.index('TIME = ') + 7:line.index('TIME = ') + 18], '%y%m%d/%H%M')
    return None




def fetch_bufkit(model, station, fcst_hour, run_year, run_month, run_day, run_hour,
                   hush, clean_it, all_fcst_hours=False):

    r"""Get BUFKIT forecast model vertical profile data
       Return a ``dict`` of 'cleaned up' model forecast data from a given model, for a given BUFKIT site identifier, forecast hour, & model-run-date

       :param model: the requested model to use (such as hrrr, rap, gfs, etc)
       :type model: str, required
       :param station: a 3-4 character BUFKIT site identifier, used exactly as listed by BUFKIT: some have a 'K' in front (such as 'KGFK'), others don't (such as 'OUN'); any case
       :type station: str, required
       :param fcst_hour: the forecast hour; the profile is valid at the model run time plus this many hours
       :type fcst_hour: int, required
       :param run_year: model run year. Leave the run date as ``None`` for the latest run.
       :type run_year: str, optional, default is `None`
       :param run_month: model run month
       :type run_month: str, optional, default is `None`
       :param run_day: model run day
       :type run_day: str, optional, default is `None`
       :param run_hour: model run hour (the initialization time, not the valid time)
       :type run_hour: str, optional, default is `None`
       :param hush: whether to 'hush' a read-out of thermodynamic and kinematic parameters when getting a data.
       :type hush: bool, optional, default is `False`
       :param all_fcst_hours: return every forecast hour in the BUFKIT file, from one download, instead of only ``fcst_hour``
       :type all_fcst_hours: bool, optional, default is `False`
       :return: clean_data, a dict of ready-to-use vertical profile data including pressure, height, temperature, dewpoint, u-wind, v-wind, & model information, or a list of them, one per forecast hour, with ``all_fcst_hours``
       :rtype: dict or list of dicts
    """

    # record process time
    st = time.time()

    print(f'> BUFKIT DATA ACCESS FUNCTION\n   ---------------------------------')

    # make sure variables are in the correct case
    model = str.lower(model)
    station = str.upper(station)

    # NAM, NAMNEST/NAM3KM, SREF, and HIRESW are no longer available as latest model from PSU, but
    # Iowa State keeps archived NAM and NAMNEST (but not SREF or HiResW)
    if model in ['nam', 'namnest'] and run_year is None:
        raise ValueError(f"{model.upper()} has been discontinued, so there is no latest run. Archived {model.upper()} runs are "
                         f"still available: give the run date and hour (run_year, run_month, run_day, run_hour; --run YYYY-MM-DD HH in the CLI). "
                         f"For the latest run, use GFS, RAP, HRRR, or RRFS.")
    if model in ['sref', 'hiresw']:
        raise ValueError(f"{model.upper()} has been discontinued and isn't in the BUFKIT archive. Use GFS, RAP, HRRR, or RRFS.")

    # Check to make sure the user-defined site ID is a valid bufkit site before continuing
    # GET BUFKIT STATIONS LISTING FROM SOUNDERPY GITHUB REPO
    BUFKIT_STATIONS = pd.read_csv(
        f'https://raw.githubusercontent.com/kylejgillett/sounderpy/main/src/BUFKIT-STATIONS-MASTER.txt',
        skiprows=7, skipinitialspace=True)
    # FIND THE STATION (exactly as requested: BUFKIT files use the listed ID, e.g. 'OUN' and 'KGFK')
    station = BUFKIT_STATIONS['ID'][find_station(BUFKIT_STATIONS['ID'], station,
        hint="BUFKIT IDs are used exactly as listed: some have a 'K' in front, such as 'KGFK', others don't, such as 'OUN'.\n"
             "A map of valid BUFKIT stations can be found here from Penn State: http://www.meteo.psu.edu/bufkit/CONUS_RAP_00.html")]

    # remove '#' for URL
    url_station = station.strip().replace('#', '%23')



    # GET MOST-RECENT RUNS FROM PSU SERVERS
    # if date variables (year, month, day) are not given, the user has 'selected' a most
    # recent forecast run, get that from PSU
    if run_year == None:
        if model not in ['gfs', 'rap', 'hrrr', 'rrfs']:
            raise ValueError(
                f"{model} is not a valid model option. Valid models for the latest run include ['GFS', 'RAP', 'HRRR', 'RRFS'] "
                f"(and ['NAM', 'NAMNEST'] for archived runs)")
        if model == 'gfs':
            model3 = 'gfs3'
        else:
            model3 = model
        data_conn = f'https://www.meteo.psu.edu/bufkit/data/{model.upper()}/{model3}_{url_station.lower()}.buf'
        data_source = 'PENN STATE BUFKIT'




    # GET ARCHIVE DATA FROM THE IEM SERVERS. CORRECT GFS & NAM MODEL NAMES
    # if date variables (year, month, day) are given, the user has 'selected' a
    # archived forecast for the given date
    else:
        if model not in ['gfs', 'nam', 'namnest', 'rap', 'hrrr', 'rrfs']:
            raise ValueError(
                f"{model} is not a valid model option. Valid models for archived runs include ['GFS', 'NAM', 'NAMNEST', 'RAP', 'HRRR', 'RRFS']")
        if model == 'namnest':
            model = 'nam4km'
        if model == 'gfs':
            model3 = 'gfs3'
        else:
            model3 = model
        if model == 'nam' and run_hour in ["06", "18"]:
            model3 = 'namm'
        data_conn = f'https://mtarchive.geol.iastate.edu/{run_year}/{run_month}/{run_day}/bufkit/{run_hour}/{model}/{model3}_{url_station.lower()}.buf'
        data_source = 'IOWA STATE IEM BUFKIT ARCHIVE'




    # GET BUFKIT FILE
    # CONVERT LINES OF BYTES TO STRINGS
    try:
        buf_file = urlopen(data_conn, timeout=BUFKIT_BACKUP_TIMEOUT if model in ncep_bufr.NOMADS_MODELS else BUFKIT_TIMEOUT)
        buf_file = [str(line).replace("b'", "").replace("\\r\\n'", "") for line in buf_file]
    except (HTTPError, URLError, TimeoutError):
        if model not in ncep_bufr.NOMADS_MODELS:
            raise
        buf_file = None



    # RRFS, HRRR & RAP BACKUP: NCEP'S OWN BUFR SOUNDINGS ON NOMADS
    # PSU & IEM sometimes fall behind or miss runs, so fall back to decoding NCEP's
    # BUFR soundings when their file is missing, or older than the newest run NCEP has posted
    if model in ncep_bufr.NOMADS_MODELS:
        name = model.upper()
        stnm = BUFKIT_STATIONS[BUFKIT_STATIONS['ID'] == station]['NUM'].values[0]
        if run_year == None:
            buf_run = _bufkit_run_time(buf_file) if buf_file else None
            if buf_run is None or buf_run < ncep_bufr.latest_expected_run(model):
                try:
                    nomads_run, nomads_file = ncep_bufr.newest_nomads(model, stnm, newer_than=buf_run, fcst_hour=fcst_hour)
                except (OSError, ValueError, NotImplementedError, KeyError) as e:
                    # never let the backup source break a request PSU can still serve
                    print(f"    > could not get {name} data from NCEP NOMADS ({type(e).__name__}: {e})")
                    nomads_file = None
                if nomads_file:
                    print(f"    > PSU {name} file is {'missing' if buf_run is None else f'from the {buf_run:%m/%d %H}Z run'}; "
                          f"using the newer {nomads_run:%m/%d %H}Z run from NCEP NOMADS")
                    buf_file = nomads_file
                    data_source = f'NCEP NOMADS {name} BUFR'
        elif buf_file is None:
            try:
                buf_file = ncep_bufr.fetch_nomads(model, stnm, datetime(int(run_year), int(run_month), int(run_day), int(run_hour)))
                print(f"    > {name} run not found at IEM; using NCEP NOMADS")
                data_source = f'NCEP NOMADS {name} BUFR'
            except (OSError, ValueError, NotImplementedError, KeyError):
                pass
        if buf_file is None:
            raise ValueError(
                f"No {name} BUFKIT data was found for {station} at PSU/IEM or NCEP NOMADS. "
                + ("RRFS soundings are only made for the 00, 06, 12 & 18Z runs, and " if model == 'rrfs' else "")
                + "NOMADS only keeps about two days")


    if clean_it:
        # SET UP DATE / TIME OBJECTS FROM THE BUFKIT FILE
        run_time = buf_file[4][buf_file[4].index('TIME') + 7:(buf_file[4].index('TIME') + 9) + 9]
        run_dt = datetime(int(f'20{run_time[0:2]}'), int(run_time[2:4]), int(run_time[4:6]), int(run_time[7:9]))
        sfc_table = _bufkit_surface_table(buf_file)
        sfc_elev = _bufkit_site_elevation(buf_file)
        hr_deltas = {
            'gfs': [1, 180], 'hrrr': [1, 48], 'rrfs': [1, 84],
            'rap': [1, 51], 'nam': [1, 48],
            'namnest': [1, 60], 'nam4km': [1, 60]}



        # PARSE ONE FORECAST HOUR FROM THE FILE INTO A CLEAN_DATA DICT
        def parse_hour(fcst_hour):
            fct_dt = run_dt + timedelta(hours=fcst_hour)
            tmp_data, sounding_headers, derived_headers = [], '', ''
            recordSounding = False

            # Loop over each line in data file
            for line in buf_file:
                # Stop at the next forecast hour's sounding, or at the surface data after the last one
                if recordSounding and ('TIME = ' in line or 'YYMMDD/HHMM' in line):
                    break
                # Find start of sounding data
                if f'TIME = {fct_dt.strftime("%y%m%d/%H")}00' in line:
                    recordSounding = True
                if 'SNPARM' in line:
                    sounding_headers = line[line.index('=') + 2:].replace(' ', '').split(';')
                if 'STNPRM' in line:
                    derived_headers = line[line.index('=') + 2:].replace(' ', '').split(';')
                # Append data line to temp data list
                if recordSounding:
                    tmp_data.append(line)

            if not tmp_data:
                raise ValueError(
                    f"The data for the model and forecast hour you requested, from the model-run date you requested, at the BUFKIT site you requested, does not appear to exist\n" +
                    f"Please try a different model, forecast hour, run date or BUFKIT site")



            # SET UP UTILS
            station_headers = ['STID', 'STNM', 'TIME', 'SLAT', 'SLON', 'SELV', 'STIM']
            tmp_str = ''
            recordStationInfo, recordDerivedQty, recordSoundingQty = False, False, True
            station_metadata, derived_data, sounding_data = [], [], []



            # Check if the last line is blank
            if tmp_data[-1].strip() != '':
                # Add a blank line at the end
                tmp_data.append('')



            # PARSE THROUGH FILE, SPLIT LINES AND RECORD DATA WE WANT TO KEEP
            for line in tmp_data:
                # Check for station information
                if recordStationInfo and line == '':
                    # Break values up to only be seperated by one whitespace
                    station_info = (tmp_str.replace(' = ', ' '))
                    # Split values into list
                    station_info = station_info.split(' ')
                    # Remove label values
                    station_info = [x for x in station_info if x not in station_headers]
                    while '' in station_info:
                        station_info.remove('')
                    # Add to main list
                    station_metadata.append(station_info)
                    # Reset temp vars
                    tmp_str = ''
                    recordStationInfo = False
                if any(var in line for var in station_headers):
                    recordStationInfo = True
                    tmp_str += (' ' + line)
                # Check for derived sounding quantities
                if recordDerivedQty == True and line == '':
                    # Break values up to only be seperated by one whitespace
                    derived_qty = (tmp_str.replace(' = ', ' '))
                    # Split values into list
                    derived_qty = derived_qty.split(' ')
                    # Remove non-numeric values
                    derived_qty = [x for x in derived_qty if x not in derived_headers]
                    while '' in derived_qty:
                        derived_qty.remove('')
                    # Add to main list
                    derived_data.append(derived_qty)
                    # Reset temp vars
                    tmp_str = ''
                    recordDerivedQty = False
                if any(var in line for var in derived_headers):
                    recordDerivedQty = True
                    tmp_str += (' ' + line)
                # Check for sounding quantities
                if any(var in line for var in sounding_headers):
                    recordSoundingQty = True
                if recordSoundingQty and line == '':
                    level_list = []
                    # Split data string into values
                    data_list = tmp_str.split(' ')
                    # Remove empty indices
                    while '' in data_list:
                        data_list.remove('')
                    # Break data up into pressure levels
                    for i in range(0, len(data_list), len(sounding_headers)):
                        level_list.append(data_list[i:len(sounding_headers) + i])
                elif recordSoundingQty:
                    if any(var in line for var in sounding_headers) == False:
                        tmp_str += (' ' + line)



            if 'level_list' not in locals():
                raise ValueError(
                    f"The data for the model and forecast hour you requested, from the model-run date you requested, at the BUFKIT site you requested, does not appear to exist\n" +
                    f"Please try a different model, forecast hour, run date or BUFKIT site")


            # CREATE BLANK LISTS
            p = []
            z = []
            T = []
            Td = []
            ws = []
            wd = []
            omega = []

            # APPEND LISTS WITH DATA FROM BUFKIT FILES
            if model in ['gfs']:
                for i in range(0, len(level_list)):
                    p.append(float(level_list[i][0]))
                    z.append(float(level_list[i][8]))
                    T.append(float(level_list[i][1]))
                    Td.append(float(level_list[i][3]))
                    ws.append(float(level_list[i][6]))
                    wd.append(float(level_list[i][5]))
                    omega.append(float(level_list[i][7]))
            else:
                for i in range(0, len(level_list)):
                    p.append(float(level_list[i][0]))
                    z.append(float(level_list[i][9]))
                    T.append(float(level_list[i][1]))
                    Td.append(float(level_list[i][3]))
                    ws.append(float(level_list[i][6]))
                    wd.append(float(level_list[i][5]))
                    omega.append(float(level_list[i][7]))


            # START THE PROFILE AT THE MODEL'S SURFACE
            # The sounding levels are model levels: the lowest is ~10 m (HRRR, RAP, RRFS) or ~20 m (NAM) above
            # ground, so the surface pressure and 2 m temperature & dewpoint in the file's surface table go
            # underneath as a surface level, the way an observed sounding starts with the surface observation.
            # That level keeps the lowest model level's wind: the table's 10 m wind is a separate diagnostic
            # that is often stronger than the model level beside it, which would put a false kink at the
            # bottom of the hodograph. GFS files already put their lowest level at the ground, but with the
            # lowest model level's temperature & dewpoint, so only those two are replaced there.
            row = sfc_table.get(fct_dt.strftime('%y%m%d/%H%M'))
            if row and sfc_elev is not None and p:
                sfc = [row.get(name, np.nan) for name in ('PRES', 'T2MS', 'TD2M')]
                sfc_p, sfc_T, sfc_Td = sfc
                if not np.isnan([sfc_T, sfc_Td]).any() and z[0] - sfc_elev <= BUFKIT_SFC_SAME_LEVEL_M:
                    T[0], Td[0] = sfc_T, min(sfc_Td, sfc_T)
                elif not np.isnan(sfc).any() and 0 < sfc_p - p[0] <= BUFKIT_SFC_MAX_DP and sfc_elev < z[0]:
                    p.insert(0, sfc_p)
                    z.insert(0, sfc_elev)
                    T.insert(0, sfc_T)
                    Td.insert(0, min(sfc_Td, sfc_T))
                    ws.insert(0, ws[0])
                    wd.insert(0, wd[0])
                    omega.insert(0, omega[0])


            # CALCULATE U AND V COMPONENTS
            u = list(mpcalc.wind_components(ws * units.kts, wd * units.degrees)[0].m)
            v = list(mpcalc.wind_components(ws * units.kts, wd * units.degrees)[1].m)



            # DEFINE find_nearest() FUNCTION
            def find_nearest(array, value):
                array = np.asarray(array)
                nearest_idx = (np.abs(array - value)).argmin()
                return nearest_idx



            # FIND P LEVEL AT 50hPa
            hPa50 = find_nearest(p, 50)



            # ARRANGE DATA IN CLEAN_DATA DICT
            clean_data = {}
            lists = [p[0:hPa50], z[0:hPa50], T[0:hPa50], Td[0:hPa50], u[0:hPa50], v[0:hPa50], omega[0:hPa50]]
            keys = ['p', 'z', 'T', 'Td', 'u', 'v', 'omega']
            units_list = ['hPa', 'meter', 'degC', 'degC', 'kt', 'kt', 'Pa/sec']
            for key, lst, unit in zip(keys, lists, units_list):
                clean_data[key] = lst * units(unit)



            # create dict of data
            clean_data['site_info'] = {
                'site-id': BUFKIT_STATIONS[BUFKIT_STATIONS['ID'] == station]['ID'].str.strip().values[0],
                'site-name': BUFKIT_STATIONS[BUFKIT_STATIONS['ID'] == station]['NAME'].str.strip().values[0],
                'site-lctn': BUFKIT_STATIONS[BUFKIT_STATIONS['ID'] == station]['LOC'].str.strip().values[0],
                'site-latlon': [BUFKIT_STATIONS[BUFKIT_STATIONS['ID'] == station]['LAT'].values[0],
                                BUFKIT_STATIONS[BUFKIT_STATIONS['ID'] == station]['LON'].values[0]],
                'site-elv': BUFKIT_STATIONS[BUFKIT_STATIONS['ID'] == station]['EL(m)'].values[0],
                'source': 'BUFKIT FORECAST PROFILE',
                'model': str.upper(model),
                'fcst-hour': f'F{int(fcst_hour):02d}',
                'run-time': [run_dt.strftime("%Y"), run_dt.strftime("%m"), run_dt.strftime("%d"), run_dt.strftime("%H")],
                'valid-time': [fct_dt.strftime("%Y"), fct_dt.strftime("%m"), fct_dt.strftime("%d"), fct_dt.strftime("%H")],
                'data-source': data_source
            }

            clean_data['titles'] = {
                'top_title': f"BUFKIT MODEL FORECAST PROFILE | {clean_data['site_info']['run-time'][3]}Z {clean_data['site_info']['model']} {clean_data['site_info']['fcst-hour']}",
                'left_title': f" RUN: {clean_data['site_info']['run-time'][1]}/{clean_data['site_info']['run-time'][2]}/{clean_data['site_info']['run-time'][0]} {clean_data['site_info']['run-time'][3]}Z  |  VALID: {clean_data['site_info']['valid-time'][1]}/{clean_data['site_info']['valid-time'][2]}/{clean_data['site_info']['valid-time'][0]} {clean_data['site_info']['valid-time'][3]}Z",
                'right_title': f"{clean_data['site_info']['site-id']} - {clean_data['site_info']['site-name']}, {clean_data['site_info']['site-lctn']} | {clean_data['site_info']['site-latlon'][0]}, {clean_data['site_info']['site-latlon'][1]}    "
            }


            def clean_dewpoints(td):
                for i in range(len(td)):
                    if td[i] < -130 * td[i].units: td[i] = -130 * td[i].units

            clean_dewpoints(clean_data['Td'])

            return clean_data



        # EVERY FORECAST HOUR IN THE FILE
        if all_fcst_hours:
            valid_times = [line[line.index('TIME = ') + 7:line.index('TIME = ') + 18] for line in buf_file if 'STID = ' in line and 'TIME = ' in line]
            fcst_hours = [int((datetime.strptime(t, '%y%m%d/%H%M') - run_dt).total_seconds() // 3600) for t in valid_times]
            profiles = [parse_hour(hour) for hour in fcst_hours]

            print('    > COMPLETE --------')
            elapsed_time = time.time() - st
            print('    > RUNTIME:', time.strftime("%H:%M:%S", time.gmtime(elapsed_time)))

            if not hush:
                site_info = profiles[0]['site_info']
                print(f"    > SUMMARY: {site_info['run-time'][3]}Z {site_info['model']} F{fcst_hours[0]:02d}-F{fcst_hours[-1]:02d} "
                      f"({len(profiles)} forecast hours) for {site_info['site-id']}, {site_info['site-name']}")

            return profiles



        if hr_deltas[model][1] < fcst_hour:
            raise ValueError(
                f'Invalid forecast hour -- BUFKIT only stores up to F{hr_deltas[model][1]:02d} for the {str.upper(model)}')

        clean_data = parse_hour(fcst_hour)



        print('    > COMPLETE --------')
        elapsed_time = time.time() - st
        print('    > RUNTIME:', time.strftime("%H:%M:%S", time.gmtime(elapsed_time)))


        if not hush:
            print(
                f"    > SUMMARY: {clean_data['site_info']['run-time'][3]}Z {clean_data['site_info']['model']} {clean_data['site_info']['fcst-hour']} for {clean_data['site_info']['site-id']}, "
                f"{clean_data['site_info']['site-name']} at {clean_data['site_info']['valid-time'][1]}-{clean_data['site_info']['valid-time'][2]}-{clean_data['site_info']['valid-time'][0]}-{clean_data['site_info']['valid-time'][3]}Z")

            # hide the calculation warnings for this printout only
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sounding_params(clean_data).print_vals()


        return clean_data

    else:
        return buf_file
