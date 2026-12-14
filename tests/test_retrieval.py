"""Data retrieval: offline routing of the public get_* functions, the RAOB/IGRA station list, surface observations,
and live data tests.

The routing tests mock each backend and check SounderPy calls it with the right arguments. Tests marked
``network`` contact the real archives and only run with ``pytest --network``.
"""

from __future__ import annotations

import re
from datetime import datetime, timedelta, timezone

import numpy as np
import pytest

import sounderpy as spy
from sounderpy import sounderpy as public_api
from sounderpy import utils
from sounderpy.data import sfc_obs

from helpers import make_winter_profile


def assert_clean_profile(data, min_levels=10):
    """Structural and physical checks on a retrieved ``clean_data`` dict (not exact values, which archives can change)."""
    assert {"p", "z", "T", "Td", "u", "v", "site_info"} <= set(data)

    lengths = set()
    for key in ("p", "z", "T", "Td", "u", "v"):
        assert hasattr(data[key], "units"), f"{key!r} has no units"
        assert np.ndim(data[key].m) == 1
        lengths.add(len(data[key]))
    assert len(lengths) == 1 and lengths.pop() >= min_levels

    p, z = data["p"].to("hPa").m, data["z"].to("m").m
    T, Td = data["T"].to("degC").m, data["Td"].to("degC").m
    assert np.count_nonzero(np.isfinite(p)) >= min_levels and np.nanmin(p) > 0
    # allow a few problem levels, but the profile should mostly run upward
    assert np.mean(np.diff(p[np.isfinite(p)]) <= 0) >= 0.9
    assert np.mean(np.diff(z[np.isfinite(z)]) >= 0) >= 0.9
    ok = np.isfinite(T) & np.isfinite(Td)
    assert np.max(Td[ok] - T[ok]) <= 1.0
    assert {"source", "valid-time"} <= set(data["site_info"])


def capture(monkeypatch, name, result):
    """Replace a backend on the public API module; return the list of argument tuples it receives."""
    calls = []
    monkeypatch.setattr(public_api, name, lambda *args: calls.append(args) or result)
    return calls


# -----------------------------------------------------------------------------
# OFFLINE ROUTING
# -----------------------------------------------------------------------------

def test_get_obs_data_forwards_arguments(monkeypatch):
    calls = capture(monkeypatch, "fetch_obs", {"backend": "obs"})
    assert spy.get_obs_data("DTX", "2024", "05", "21", "00", hush=True, clean_it=True) == {"backend": "obs"}
    assert calls == [("DTX", "2024", "05", "21", "00", True, True)]


def test_get_bufkit_data_forwards_arguments(monkeypatch):
    calls = capture(monkeypatch, "fetch_bufkit", {"backend": "bufkit"})
    result = spy.get_bufkit_data("hrrr", "KOUN", 3, "2024", "05", "21", "00", hush=True, clean_it=True, all_fcst_hours=True)
    assert result == {"backend": "bufkit"}
    assert calls == [("hrrr", "KOUN", 3, "2024", "05", "21", "00", True, True, True)]


def test_bufkit_surface_table_is_read_by_valid_time():
    from sounderpy.data.bufkit_data import _bufkit_surface_table, _bufkit_site_elevation

    buf_file = [
        "STID = KBIS STNM = 727640 TIME = 261212/2000",
        "SLAT = 46.77 SLON = -100.75 SELV = 502",
        "STIM = 0",
        "",
        "PRES TMPC TMWC DWPC THTE DRCT SKNT OMEG",
        "CFRL HGHT",
        "947.10 -2.26 -5.09 -11.88 279.89 289.34 19.36 -0.40",
        "0.00 509.54",
        "STN YYMMDD/HHMM PMSL PRES SKTC STC1 SNFL WTNS",
        "P01M C01M T2MS TD2M",
        "727640 261212/2000 1009.20 948.00 -0.46 272.70 -9999.00 8.00",
        "-9999.00 -9999.00 -1.96 -11.64",
        "727640 261212/2100 1008.70 947.50 -1.36 271.80 0.00 8.00",
        "0.00 0.00 -2.66 -11.90'",
    ]
    table = _bufkit_surface_table(buf_file)
    assert list(table) == ["261212/2000", "261212/2100"]
    assert table["261212/2000"]["PRES"] == 948.0
    assert table["261212/2000"]["T2MS"] == -1.96
    assert np.isnan(table["261212/2000"]["P01M"])  # -9999 is missing
    assert table["261212/2100"]["TD2M"] == -11.9  # a stray quote from the download is ignored
    assert _bufkit_site_elevation(buf_file) == 502.0
    assert _bufkit_surface_table(buf_file[:8]) == {}


def test_non_rap_model_routes_to_model_backend(monkeypatch):
    calls = capture(monkeypatch, "fetch_model", {"backend": "model"})
    result = spy.get_model_data("era5", [44.58, -100.82], "2024", "08", "28", "18", dataset="era5", box_avg_size=0.25,
                                hush=True, clean_it=True)
    assert result == {"backend": "model"}
    assert calls == [("era5", [44.58, -100.82], "2024", "08", "28", "18", "era5", 0.25, True, True)]


@pytest.mark.parametrize("model", ["rap", "ruc", "rap-ruc", "RAP-RUC"])
def test_rap_ruc_models_route_to_grib_retriever(monkeypatch, model):
    calls = capture(monkeypatch, "get_rapruc_data", {"backend": "rapruc"})
    result = spy.get_model_data(model, [44.58, -100.82], "2024", "08", "28", "18", box_avg_size=0.25, hush=True, clean_it=False)
    assert result == {"backend": "rapruc"}
    assert calls == [([44.58, -100.82], "2024", "08", "28", "18", None, 0.25, True, False)]


@pytest.mark.parametrize(("model", "run", "message"), [
    ("nam", None, "NAM has been discontinued, so there is no latest run. Archived NAM runs are still available"),
    ("NAMNEST", None, "NAMNEST has been discontinued, so there is no latest run"),
    ("sref", None, "SREF has been discontinued and isn't in the BUFKIT archive"),
    ("hiresw", ("2024", "01", "24", "12"), "HIRESW has been discontinued and isn't in the BUFKIT archive"),
])
def test_discontinued_bufkit_models_are_rejected_without_network(model, run, message):
    from sounderpy.data.bufkit_data import fetch_bufkit

    run = run or (None, None, None, None)
    with pytest.raises(ValueError, match=re.escape(message)):
        fetch_bufkit(model, "KGFK", 1, *run, hush=True, clean_it=True)


def test_invalid_model_name_is_rejected_without_network():
    with pytest.raises(ValueError, match="not a valid model"):
        spy.get_model_data("definitely-not-a-model", [44.58, -100.82], "2024", "08", "28", "18", hush=True)


def test_acars_connection_object_stores_requested_time():
    conn = spy.acars_data("2024", "05", "21", "00")
    assert (conn.year, conn.month, conn.day, conn.hour) == ("2024", "05", "21", "00")


# -----------------------------------------------------------------------------
# RAOB / IGRA STATION LIST (packaged RAOB-STATIONS-MASTER.csv)
# -----------------------------------------------------------------------------

def test_station_list_ships_with_unique_ids():
    df = utils.load_raob_stations()
    assert len(df) > 3000
    for col in ("WMO", "ICAO", "IGRA_ID"):
        ids = df.loc[df[col] != "", col]
        assert not ids.duplicated().any(), f"duplicate {col} values"
    assert (df.loc[df["WMO"] != "", "WMO"].str.len() == 5).all()   # zero-padded text


def test_station_list_copies_match():
    """The packaged list must match the latest build in tools/station_list/ (when that folder exists)."""
    from pathlib import Path
    built = Path(__file__).resolve().parents[1] / "tools" / "station_list" / "RAOB-STATIONS-MASTER.csv"
    if not built.exists():
        pytest.skip("no local station list build (tools/station_list/)")
    packaged = Path(utils.__file__).with_name("RAOB-STATIONS-MASTER.csv")
    assert built.read_bytes() == packaged.read_bytes(), \
        "tools/station_list/ and src/sounderpy/ RAOB-STATIONS-MASTER.csv differ -- rebuild with --install"


@pytest.mark.parametrize("station_id, wmo", [
    ("KOUN", "72357"), ("OUN", "72357"), ("oun", "72357"),        # ICAO, 3-letter U.S. form, any case
    ("72357", "72357"), ("USM00072357", "72357"),                    # WMO number, IGRAv2 ID
    ("1001", "01001"), ("01001", "01001"), ("ENJA", "01001"),        # leading-zero WMO numbers
    ("VEGT", "42410"), ("OTX", "72786"),                             # alternate ICAO code -> Spokane
    ("KNKX", "72293"), ("NKX", "72293"), ("KMYF", "72293"),          # Miramar, not the closed San Diego 72290
    ("PGAC", "91212"), ("PTTP", "91348"),                            # same pattern: Guam, Pohnpei
])
def test_find_raob_station_accepts_any_id(station_id, wmo):
    assert utils.find_raob_station(station_id)["WMO"] == wmo


def test_no_inactive_station_holds_an_active_stations_alternate_icao():
    """An ICAO code an active station lists in ICAO_ALT must not be the main ICAO of an inactive station
    (tools/build_station_list.py moves it), or the lookup would find the closed station first."""
    df = utils.load_raob_stations()
    inactive_icao = set(df.loc[(df["ACTIVE"] != "Y") & (df["ICAO"] != ""), "ICAO"])
    active_alt = {code for codes in df.loc[df["ACTIVE"] == "Y", "ICAO_ALT"] for code in codes.split()}
    assert not inactive_icao & active_alt


def test_find_raob_station_prefers_active_station(monkeypatch):
    import pandas as pd
    rows = [{"WMO": "11111", "ICAO": "KAAA", "ICAO_ALT": "", "IGRA_ID": "", "ACTIVE": ""},
            {"WMO": "22222", "ICAO": "KBBB", "ICAO_ALT": "KAAA", "IGRA_ID": "", "ACTIVE": "Y"},
            {"WMO": "33333", "ICAO": "KCCC", "ICAO_ALT": "", "IGRA_ID": "", "ACTIVE": ""}]
    monkeypatch.setattr(utils, "load_raob_stations", lambda: pd.DataFrame(rows))
    assert utils.find_raob_station("KAAA")["WMO"] == "22222"   # active alternate beats inactive main ICAO
    assert utils.find_raob_station("AAA")["WMO"] == "22222"
    assert utils.find_raob_station("KCCC")["WMO"] == "33333"   # an inactive station is still found


def test_stations_with_no_known_data_are_flagged():
    """tools/build_station_list.py notes every row with no IGRAv2 record, no recent Wyoming data and no active
    status, and the package flags the same rows (old San Diego 72290 yes, the active Miramar site 72293 no)."""
    df = utils.load_raob_stations()
    flagged = df.apply(utils.raob_station_has_no_known_data, axis=1)
    noted = df["NOTE"].str.contains("no IGRA record or recent Wyoming data", regex=False)
    assert flagged.any()
    assert (flagged == noted).all()
    assert utils.raob_station_has_no_known_data(utils.find_raob_station("72290"))
    assert not utils.raob_station_has_no_known_data(utils.find_raob_station("72293"))


def test_find_raob_station_unknown_id():
    with pytest.raises(ValueError, match="isn't in SounderPy's RAOB/IGRA station list"):
        utils.find_raob_station("ZZZZ9")


def test_get_latlon_reads_the_packaged_list():
    lat, lon = utils.get_latlon("raob", "OUN")
    assert abs(lat - 35.18) < 0.1 and abs(lon + 97.44) < 0.1
    assert utils.get_latlon("igra", "USM00072357") == [np.round(lat, 2), np.round(lon, 2)]


def test_split_display_name():
    assert utils.split_display_name("Norman, OK") == ("Norman", "OK")
    assert utils.split_display_name("Guam") == ("Guam", "")


def fake_wyoming(monkeypatch, served_ids):
    """Replace the UW request: IDs in `served_ids` return a small profile, others a 400 like UW."""
    import pandas as pd
    import requests
    from sounderpy.data import obs_data

    requested = []

    def request_data(time, site_id):
        requested.append(site_id)
        if site_id not in served_ids:
            try:
                raise requests.HTTPError(f"Error accessing ...&id={site_id}\nServer Error ( 400: Bad Request)")
            except requests.HTTPError as e:
                raise ValueError from e
        p = np.linspace(1000, 100, 40)
        return pd.DataFrame({"pressure": p, "height": np.linspace(100, 16000, 40),
                             "temperature": np.linspace(25, -70, 40), "dewpoint": np.linspace(20, -80, 40),
                             "u_wind": np.full(40, 5.0), "v_wind": np.full(40, 5.0)})

    monkeypatch.setattr(obs_data.WyomingUpperAir, "request_data", staticmethod(request_data))
    return requested


def test_fetch_obs_falls_back_to_icao(monkeypatch):
    from sounderpy.data.obs_data import fetch_obs
    requested = fake_wyoming(monkeypatch, {"VEGT"})   # UW serves Guwahati only by ICAO
    data = fetch_obs("42410", "2026", "11", "09", "00", hush=True, clean_it=True)
    assert requested == ["42410", "VEGT"]             # one try per ID: a 400 isn't retried
    assert data["site_info"]["site-id"] == "42410"
    assert (data["site_info"]["site-name"], data["site_info"]["site-lctn"]) == ("Guwahati", "India")
    assert data["titles"]["right_title"].startswith("42410 - Guwahati, India | 26.1, 91.58")


def test_fetch_obs_keeps_leading_zeros(monkeypatch):
    from sounderpy.data.obs_data import fetch_obs
    requested = fake_wyoming(monkeypatch, {"01001"})
    data = fetch_obs("ENJA", "2026", "11", "09", "00", hush=True, clean_it=True)
    assert requested == ["01001"]
    assert data["site_info"]["site-id"] == "ENJA"
    assert data["titles"]["right_title"].startswith("ENJA - Jan Mayen | ")   # no empty region


@pytest.mark.parametrize(("station", "label"), [
    ("NKX", "KNKX"), ("KNKX", "KNKX"),    # an alternate ICAO: labeled as asked, not with 72293's main code KMYF
    ("KMYF", "KMYF"), ("72293", "72293"), ("OUN", "KOUN"),
])
def test_fetch_obs_labels_the_station_as_requested(monkeypatch, station, label):
    from sounderpy.data.obs_data import fetch_obs
    fake_wyoming(monkeypatch, {"72293", "72357"})
    data = fetch_obs(station, "2024", "05", "20", "00", hush=True, clean_it=True)
    assert data["site_info"]["site-id"] == label
    assert data["titles"]["right_title"].startswith(f"{label} - ")


def test_fetch_obs_warns_for_station_with_no_known_data(monkeypatch):
    """A flagged station is still requested (Wyoming may hold old soundings), but with a warning."""
    import warnings
    from sounderpy.data.obs_data import fetch_obs
    requested = fake_wyoming(monkeypatch, {"72290", "72293"})
    with pytest.warns(UserWarning, match=r"Station '72290' \(San Diego, CA\) has no IGRAv2 record"):
        fetch_obs("72290", "1975", "01", "15", "00", hush=True, clean_it=True)
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*has no IGRAv2 record")
        fetch_obs("72293", "1975", "01", "15", "00", hush=True, clean_it=True)
    assert requested == ["72290", "72293"]


def failing_wyoming(monkeypatch, responses):
    """Replace the UW request: each ID fails with its HTTP status, or 'down' for no response at all."""
    import requests
    from sounderpy.data import obs_data

    requested = []

    def request_data(time, site_id):
        requested.append(site_id)
        status = responses[site_id]
        if status == "down":
            raise requests.ConnectionError("Max retries exceeded")
        try:
            raise requests.HTTPError(f"Error accessing ...&id={site_id}\nServer Error ( {status}: Unable to retrieve)")
        except requests.HTTPError as e:
            raise ValueError from e

    monkeypatch.setattr(obs_data.WyomingUpperAir, "request_data", staticmethod(request_data))
    monkeypatch.setattr(obs_data.time, "sleep", lambda seconds: None)
    return requested


@pytest.mark.parametrize(("responses", "message"), [
    ({"72632": 400, "KDTX": 404}, "The Wyoming Upper Air Archive has no data for station DTX on 05/21/2024 at 03z"),
    ({"72632": 503, "KDTX": 503}, "The Wyoming Upper Air Archive is unavailable right now (HTTP 503), so station DTX"),
    ({"72632": 404, "KDTX": 503}, "is unavailable right now (HTTP 503)"),  # one ID couldn't be checked
    ({"72632": "down", "KDTX": "down"}, "is unavailable right now (no response)"),
    ({"72632": 502, "KDTX": "down"}, "is unavailable right now (HTTP 502, no response)"),
])
def test_wyoming_failures_say_whether_the_data_or_the_archive_is_missing(monkeypatch, responses, message):
    from sounderpy.data.obs_data import WYOMING_TRIES, fetch_obs

    requested = failing_wyoming(monkeypatch, responses)
    with pytest.raises(ValueError, match=re.escape(message)):
        fetch_obs("DTX", "2024", "05", "21", "03", hush=True, clean_it=True)
    # a 400/404 is final; a server problem is retried WYOMING_TRIES times
    assert requested.count("72632") == (1 if responses["72632"] in (400, 404) else WYOMING_TRIES)


# -----------------------------------------------------------------------------
# RADAR MOSAIC
# -----------------------------------------------------------------------------

@pytest.mark.parametrize(("valid_time", "message"), [
    (["2023", "08", "05", "18"], "no radar mosaic for 08/05/2023 18:00Z: the mosaic archive only keeps about the last month"),
    (None, "the radar server may be unavailable, try again later"),
])
def test_missing_radar_mosaic_says_why(monkeypatch, valid_time, message):
    from sounderpy.data import radar_utils

    def no_catalog(url):
        raise OSError("404 catalog not found")

    monkeypatch.setattr(radar_utils, "TDSCatalog", no_catalog)
    data = make_winter_profile("fzra")
    now = datetime.now(timezone.utc)
    data["site_info"]["valid-time"] = valid_time or [f"{now:%Y}", f"{now:%m}", f"{now:%d}", f"{now:%H}"]
    with pytest.raises(ValueError, match=re.escape(message)):
        radar_utils.get_radar_mosaic(data, 2, "sounding")


def test_missing_radar_mosaic_is_a_sounderpy_warning(monkeypatch):
    import matplotlib.pyplot as plt
    from sounderpy.plot import components
    from sounderpy.plot.style import _get_plot_theme

    monkeypatch.setattr(components, "get_radar_mosaic", lambda *args: (_ for _ in ()).throw(ValueError("no radar mosaic for X")))
    with pytest.warns(utils.SounderPyWarning, match="Radar mosaic could not be plotted: no radar mosaic for X"):
        assert components._plot_map_mosaic_radar(plt.figure().add_subplot(), {}, 2, "sounding", _get_plot_theme(),
                                                 show_timestamp=False) is False


# -----------------------------------------------------------------------------
# SURFACE OBSERVATIONS (winter figure)
# -----------------------------------------------------------------------------

def test_sounding_valid_time_handles_hours_and_minutes():
    data = make_winter_profile("fzra")
    assert sfc_obs.sounding_valid_time(data) == datetime(2026, 1, 1, 0, 0, tzinfo=timezone.utc)

    # ACARS gives hour and minute
    data["site_info"]["valid-time"] = ["2024", "01", "15", "14:18"]
    assert sfc_obs.sounding_valid_time(data) == datetime(2024, 1, 15, 14, 18, tzinfo=timezone.utc)


def test_future_valid_time_has_no_observation(monkeypatch):
    def should_not_fetch(*args, **kwargs):
        raise AssertionError("a future valid time should not be fetched")

    monkeypatch.setattr(sfc_obs, "fetch_obs", should_not_fetch)
    monkeypatch.setattr(sfc_obs, "nearest_stations", lambda *args, **kwargs: [("KSYN", "SYNTHETIC", 1.0)])
    data = make_winter_profile("fzra")
    data["site_info"]["valid-time"] = [str(datetime.now(timezone.utc).year + 1), "01", "01", "00"]

    assert sfc_obs.sounding_obs(data) is None


# -----------------------------------------------------------------------------
# RAP/RUC GRIB PARSING FROM SEVERAL THREADS (small GRIB files written at test time)
# -----------------------------------------------------------------------------

GRIB_LEVELS = {1000: (100, 298), 850: (1500, 290), 700: (3000, 280), 500: (5600, 262), 300: (9200, 232), 200: (11800, 218)}


def write_rapruc_grib(directory, name, offset):
    """Write a small RAP-style pressure file and native file (5x5 grid around 44N, 100W)."""
    eccodes = pytest.importorskip("eccodes")

    def write(f, short, level_type, level, value):
        h = eccodes.codes_grib_new_from_samples("regular_ll_sfc_grib2")
        for key, val in {"Ni": 5, "Nj": 5, "latitudeOfFirstGridPointInDegrees": 46, "longitudeOfFirstGridPointInDegrees": 258,
                         "latitudeOfLastGridPointInDegrees": 42, "longitudeOfLastGridPointInDegrees": 262,
                         "iDirectionIncrementInDegrees": 1, "jDirectionIncrementInDegrees": 1}.items():
            eccodes.codes_set(h, key, val)
        eccodes.codes_set(h, "typeOfLevel", level_type)
        if level is not None:
            eccodes.codes_set(h, "level", level)
        eccodes.codes_set(h, "shortName", short)
        eccodes.codes_set_values(h, np.full(25, float(value)))
        eccodes.codes_write(h, f)
        eccodes.codes_release(h)

    pressure_file, native_file = directory / f"{name}_prs.grib2", directory / f"{name}_nat.grib2"
    with open(pressure_file, "wb") as f:
        for p, (gh, t) in GRIB_LEVELS.items():
            write(f, "gh", "isobaricInhPa", p, gh)
            write(f, "t", "isobaricInhPa", p, t + offset)
            write(f, "r", "isobaricInhPa", p, 60)
            write(f, "w", "isobaricInhPa", p, -0.1)
            write(f, "u", "isobaricInhPa", p, p / 50 + offset)
            write(f, "v", "isobaricInhPa", p, -p / 100 - offset)
    with open(native_file, "wb") as f:
        write(f, "2t", "heightAboveGround", 2, 300 + offset)
        write(f, "2r", "heightAboveGround", 2, 55)
        write(f, "10u", "heightAboveGround", 10, 3 + offset)
        write(f, "10v", "heightAboveGround", 10, 4 - offset)
        write(f, "sp", "surface", None, 98000)
        write(f, "orog", "surface", None, 300)
    return {"pressure_file": str(pressure_file), "native_file": str(native_file)}


@pytest.fixture(scope="module")
def rapruc_grib_cases(tmp_path_factory):
    pytest.importorskip("cfgrib")
    directory = tmp_path_factory.mktemp("rapruc_grib")
    return [write_rapruc_grib(directory, "a", 0.0), write_rapruc_grib(directory, "b", -5.0)]


def run_together(func, cases, repeats=5):
    """Call ``func`` on every case at the same moment from separate threads, ``repeats`` times over."""
    import threading
    from concurrent.futures import ThreadPoolExecutor

    results = []
    with ThreadPoolExecutor(max_workers=len(cases)) as pool:
        for _ in range(repeats):
            barrier = threading.Barrier(len(cases))

            def call(case):
                barrier.wait()
                return func(case)

            results.append(list(pool.map(call, cases)))
    return results


def test_rapruc_grib_parsing_is_thread_safe(rapruc_grib_cases):
    from sounderpy.data.rapruc_grib_parser import parse_rapruc_grib

    def parse(case):
        return parse_rapruc_grib(latlon=[44.0, -100.0], valid_time="2022-05-31 01:00", **case)

    expected = [parse(case) for case in rapruc_grib_cases]
    # the two files differ, so a profile mixed up with the other thread's data would not match
    assert not np.allclose(expected[0]["T"].m, expected[1]["T"].m, equal_nan=True)

    for run in run_together(parse, rapruc_grib_cases):
        for data, reference in zip(run, expected):
            assert_clean_profile(data, min_levels=30)
            for key in ("p", "z", "T", "Td", "u", "v"):
                assert np.all(np.isfinite(data[key].m)), f"{key!r} has missing values"
                np.testing.assert_allclose(data[key].m, reference[key].m)


def test_rapruc_grib_subsetting_is_thread_safe(rapruc_grib_cases):
    import xarray as xr
    from sounderpy.data.rapruc_grib_parser import subset_rapruc_grib

    def subset(case):
        return subset_rapruc_grib(latlon=[44.0, -100.0], **case)

    expected = [subset(case) for case in rapruc_grib_cases]

    for run in run_together(subset, rapruc_grib_cases):
        for raw, reference in zip(run, expected):
            assert set(raw) == {"pressure", "2m", "10m", "surface"}
            assert {"gh", "t", "r", "w", "u", "v"} <= set(raw["pressure"].data_vars)
            for key in raw:
                # values, coordinates, and dims only: the GRIB 'history' attribute holds a timestamp
                xr.testing.assert_equal(raw[key], reference[key])


# -----------------------------------------------------------------------------
# LIVE DATA (pytest --network)
# -----------------------------------------------------------------------------

@pytest.mark.network
def test_live_ncep_profile_stops_at_100_hpa():
    # NCEP-FNL goes up to 0.01 hPa, with 0 % RH (no dewpoint) above about 100 hPa
    data = spy.get_model_data("ncep", [44.58, -100.82], "2024", "08", "28", "18", hush=True)
    assert_clean_profile(data, min_levels=30)
    assert np.nanmin(data["p"].to("hPa").m) >= 100
    assert np.isfinite(data["Td"].m).all()


@pytest.mark.network
def test_live_rap_reanalysis_retrieval():
    data = spy.get_model_data("rap-ruc", [44.58, -100.82], "2024", "08", "28", "18", box_avg_size=0.25, hush=True)
    assert_clean_profile(data, min_levels=30)
    assert data["site_info"]["model"].upper() in {"RAP", "RUC"}
    assert data["site_info"]["valid-time"][:4] == ["2024", "08", "28", "18"]
    assert "archive" in data["site_info"]


# -----------------------------------------------------------------------------
# IGRAv2 station file reader (obs_data.request_igra), on small in-memory station files
# -----------------------------------------------------------------------------

def igra_sounding(station, when, levels, hour=None, rh=False):
    """One sounding in IGRAv2 text format: mandatory levels with temperature, and dewpoint depression or RH."""
    hour = f"{when.hour:02d}" if hour is None else hour
    # fixed columns from igra2-data-format.txt
    header = f"#{station} {when:%Y %m %d} {hour} 9999 {len(levels):4d} {'ncdc6210':8s} {'ncdc6210':8s} {404667:7d} {-800800:8d}\n"
    body = ""
    for p, z, t in levels:
        # LVLTYP1 LVLTYP2 _ ETIME _ PRESS PFLAG GPH ZFLAG TEMP TFLAG RH _ DPDP _ WDIR _ WSPD
        rh_val, dpd = (500, -9999) if rh else (-9999, 50)
        body += f"10 {-9999:5d} {p * 100:6d} {z:5d}B{t * 10:5d}B{rh_val:5d} {dpd:5d} {270:5d} {100:5d}\n"
    return header + body


def igra_zip(text):
    import io
    import zipfile
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("TEST-data.txt", text)
    return buf.getvalue()


LEVELS = [(1000, 100, 20), (850, 1500, 10), (700, 3000, 0), (500, 5600, -18), (300, 9200, -45)]
STATION = "USM00099999"


def igra_file(*whens, **kw):
    return "".join(igra_sounding(STATION, w, LEVELS, **kw) for w in whens)


def chunked(data, size=64):
    """Iterator over data in small chunks, recording how many were read."""
    read = []
    def gen():
        for i in range(0, len(data), size):
            read.append(i)
            yield data[i:i + size]
    return gen(), read


@pytest.mark.parametrize("chunk", [7, 64, 100000])
def test_igra_reader_finds_one_sounding(chunk):
    from sounderpy.data import obs_data
    text = igra_file(datetime(1960, 1, 1, 0), datetime(1960, 1, 1, 12), datetime(1960, 1, 2, 0))
    chunks, _ = chunked(igra_zip(text), chunk)
    lines = obs_data._find_igra_sounding(obs_data._unzip_stream(chunks), STATION, datetime(1960, 1, 1, 12))
    assert len(lines) == 1 + len(LEVELS)
    assert lines[0].startswith(f"#{STATION} 1960 01 01 12")
    assert all(not line.startswith("#") for line in lines[1:])


def test_igra_reader_stops_once_past_the_date():
    from sounderpy.data import obs_data
    # a year of soundings with varied values, so the zip doesn't compress to almost nothing
    rng = np.random.default_rng(0)
    text = "".join(igra_sounding(STATION, datetime(1960, 1, 1) + timedelta(days=d),
                                 [(p, z + int(rng.integers(0, 99)), t + int(rng.integers(-5, 5))) for p, z, t in LEVELS])
                   for d in range(365))
    content = igra_zip(text)
    chunks, read = chunked(content, 64)
    assert obs_data._find_igra_sounding(obs_data._unzip_stream(chunks), STATION, datetime(1960, 1, 2, 12)) is None
    assert len(read) < len(content) / 64 / 10   # read the start of the file, not the rest


def test_igra_reader_counts_a_missing_hour_as_00z():
    from sounderpy.data import obs_data
    chunks, _ = chunked(igra_zip(igra_file(datetime(1950, 3, 4, 0), hour="99")))
    lines = obs_data._find_igra_sounding(obs_data._unzip_stream(chunks), STATION, datetime(1950, 3, 4, 0))
    assert lines and lines[0].startswith(f"#{STATION} 1950 03 04 99")


def test_igra_station_files_use_the_year_to_date_file_for_recent_dates():
    from sounderpy.data.obs_data import _igra_station_files
    now = datetime(2026, 11, 11, tzinfo=timezone.utc)
    names = lambda when: [url.rsplit("/", 2)[-2] + "/" + url.rsplit("/", 1)[-1] for url in _igra_station_files(STATION, when, now)]
    assert names(datetime(2026, 5, 1)) == [f"data-y2d/{STATION}-data-beg2026.txt.zip", f"data-y2d/{STATION}-data-beg2025.txt.zip",
                                          f"data-por/{STATION}-data.txt.zip"]
    assert names(datetime(2025, 5, 1)) == [f"data-y2d/{STATION}-data-beg2025.txt.zip", f"data-por/{STATION}-data.txt.zip"]
    assert names(datetime(2020, 5, 1)) == [f"data-por/{STATION}-data.txt.zip"]


class FakeResponse:
    def __init__(self, content, status=200):
        self.content, self.status_code = content, status

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def raise_for_status(self):
        pass

    def iter_content(self, size):
        return (self.content[i:i + size] for i in range(0, len(self.content), size))


def fake_igra(monkeypatch, files):
    """Serve `files` ({'data-por' or 'data-y2d': zip bytes}) instead of NCEI; return the URLs requested."""
    import requests
    requested = []

    def get(url, **kwargs):
        requested.append(url)
        folder = url.rsplit("/", 2)[-2]
        return FakeResponse(files[folder]) if folder in files else FakeResponse(b"", 404)

    monkeypatch.setattr(requests, "get", get)
    return requested


def test_request_igra_matches_siphon(monkeypatch):
    # the same body and header DataFrames siphon builds from the whole file
    from siphon.simplewebservice.igra2 import IGRAUpperAir
    from sounderpy.data import obs_data
    content = igra_zip(igra_file(datetime(1960, 1, 1, 0), datetime(1960, 1, 1, 12), datetime(1960, 1, 2, 0)))
    fake_igra(monkeypatch, {"data-por": content})
    body, header = obs_data.request_igra(STATION, datetime(1960, 1, 1, 12))

    class Resp:
        pass
    resp = Resp()
    resp.content = content
    monkeypatch.setattr(IGRAUpperAir, "get_path", lambda self, path: resp)
    body2, header2 = IGRAUpperAir.request_data(datetime(1960, 1, 1, 12), STATION)
    assert body.equals(body2) and header.equals(header2)
    assert list(body["pressure"]) == [p for p, _, _ in LEVELS]


def test_request_igra_missing_sounding(monkeypatch):
    from sounderpy.data import obs_data
    requested = fake_igra(monkeypatch, {"data-por": igra_zip(igra_file(datetime(1960, 1, 1, 0)))})
    with pytest.raises(obs_data.IGRANoData):
        obs_data.request_igra(STATION, datetime(1961, 1, 1, 0))
    assert len(requested) == 1


def test_fetch_obs_igra_fills_dewpoint_from_humidity_and_does_not_retry(monkeypatch):
    from sounderpy.data.obs_data import fetch_obs
    requested = fake_igra(monkeypatch, {"data-por": igra_zip(igra_sounding("USM00072520", datetime(1965, 5, 1, 0), LEVELS, rh=True))})
    data = fetch_obs("USM00072520", "1965", "05", "01", "00", hush=True, clean_it=True)
    # 50 % relative humidity at 20 deg C is a 9.3 deg C dewpoint
    assert abs(data["Td"][0].m - 9.3) < 0.1
    assert np.isfinite(data["Td"].m).all()

    requested.clear()
    with pytest.raises(ValueError, match="no available data"):
        fetch_obs("USM00072520", "1965", "05", "02", "00", hush=True, clean_it=True)
    assert len(requested) == 1   # IGRAv2 answered; one download, no retry


@pytest.mark.network
def test_live_old_igra_sounding_builds(tmp_path):
    # Jan Mayen, 1958: six mandatory levels, humidity only, no winds -- crashed sounding_params before
    from sounderpy.calc import sounding_params
    data = spy.get_obs_data("JNM00001005", "1958", "01", "15", "00", hush=True)
    assert len(data["p"]) == 6
    with pytest.warns(Warning):
        params = sounding_params(data).calc()
    assert np.isfinite(params["thermo"]["mucape"]) or np.ma.is_masked(params["thermo"]["mucape"])


@pytest.mark.network
def test_live_igra_retrieval():
    data = spy.get_obs_data("USM00072357", "2024", "05", "20", "00", hush=True)
    assert_clean_profile(data, min_levels=15)


@pytest.mark.network
def test_live_raob_retrieval():
    data = spy.get_obs_data("DTX", "2024", "05", "21", "00", hush=True)
    assert_clean_profile(data, min_levels=15)
    assert data["site_info"]["source"] == "RAOB OBSERVED PROFILE"


@pytest.mark.network
def test_live_bufkit_retrieval():
    data = spy.get_bufkit_data("gfs", "KMOP", 6, "2023", "08", "05", "12", hush=True)
    assert_clean_profile(data)
    assert data["site_info"]["source"] == "BUFKIT FORECAST PROFILE"
    assert data["site_info"]["model"] == "GFS"


@pytest.mark.network
def test_live_bufkit_surface_level_goes_under_the_lowest_model_level(monkeypatch):
    from sounderpy.data import bufkit_data

    run = ("2026", "06", "15", "12")
    data = spy.get_bufkit_data("hrrr", "OUN", 7, *run, hush=True)
    monkeypatch.setattr(bufkit_data, "_bufkit_surface_table", lambda buf_file: {})
    model_levels = spy.get_bufkit_data("hrrr", "OUN", 7, *run, hush=True)
    assert_clean_profile(data)
    assert len(data["p"]) == len(model_levels["p"]) + 1
    assert data["p"][0] > data["p"][1] and data["z"][0] < data["z"][1]
    assert 5 < (data["z"][1] - data["z"][0]).m < 30
    assert data["u"][0] == data["u"][1] and data["v"][0] == data["v"][1]
    for key in ("p", "z", "T", "Td", "u", "v", "omega"):
        assert np.allclose(data[key][1:].m, model_levels[key].m)


@pytest.mark.network
def test_live_surface_observation():
    # Grand Forks, ND, during freezing drizzle (HRRR BUFKIT 2024-01-24 12Z F01, valid 13Z)
    data = make_winter_profile("fzdz")
    data["site_info"]["site-latlon"] = [47.95, -97.18]
    data["site_info"]["valid-time"] = ["2024", "01", "24", "13"]

    obs = sfc_obs.sounding_obs(data)

    assert obs is not None
    assert obs["station"] == "KGFK"
    assert abs(obs["offset_min"]) <= 60
    assert "FZDZ" in obs["wxcodes"]


@pytest.mark.parametrize(("station", "found"), [("OUN", "OUN"), ("oun", "OUN"), ("KGFK", "KGFK")])
def test_find_station_matches_the_id_exactly(station, found):
    """BUFKIT IDs are used as typed: no 'K' is added or dropped (the files are named by the listed ID)."""
    import pandas as pd
    ids = pd.Series(["OUN", "KGFK ", "DTX"])
    assert ids[utils.find_station(ids, station)].strip() == found


@pytest.mark.parametrize(("station", "suggestion"), [("KOUN", "'OUN'"), ("GFK", "'KGFK'")])
def test_find_station_suggests_the_listed_form(station, suggestion):
    import pandas as pd
    ids = pd.Series(["OUN", "KGFK", "DTX"])
    with pytest.raises(ValueError, match=f"Did you mean .*{suggestion}"):
        utils.find_station(ids, station)


# --- NCEP-FNL file lookup: the known path, then NCAR's catalog ---------------------------------------------------

class _FakeNCSS:
    """Stands in for siphon's NCSS: has variables only at the URLs in `served`."""
    served = set()

    def __init__(self, url):
        self.url = url
        self.variables = {"Temperature_isobaric"} if url in self.served else set()


class _Ref:
    def __init__(self, catalog):
        self.catalog = catalog

    def follow(self):
        return self.catalog


class _Catalog:
    def __init__(self, refs=None, datasets=None):
        self.catalog_refs = {name: _Ref(cat) for name, cat in (refs or {}).items()}
        self.datasets = datasets or {}


class _Dataset:
    def __init__(self, url):
        self.access_urls = {"NetcdfSubset": url}


def fake_ncar(monkeypatch, served, file_names=("gdas1.fnl0p25.2024052100.f00.grib2",), title="d083003 NCEP GDAS/FNL 0.25 Degree"):
    """NCAR's server with a top catalog holding one FNL dataset, whose files sit under a new 'moved' path."""
    from sounderpy.data import model_data
    _FakeNCSS.served = set(served)
    moved = "https://thredds.rda.ucar.edu/thredds/ncss/grid/moved/d083003/2024/202405/"
    month = _Catalog(datasets={name: _Dataset(moved + name) for name in file_names})
    files = _Catalog(refs={"2024": _Catalog(refs={"202405": month})})
    top = _Catalog(refs={title: _Catalog(refs={"d083003 Files": files}), "d010083 Alaska": _Catalog()})
    opened = []
    monkeypatch.setattr(model_data, "NCSS", _FakeNCSS)
    monkeypatch.setattr(model_data, "TDSCatalog", lambda url: opened.append(url) or top)
    return model_data, moved, opened


def test_ncep_fnl_uses_the_known_path_without_the_catalog(monkeypatch):
    known = "https://thredds.rda.ucar.edu/thredds/ncss/grid/files/d083003/2024/202405/gdas1.fnl0p25.2024052100.f00.grib2"
    model_data, _, opened = fake_ncar(monkeypatch, {known})
    assert model_data._ncep_fnl_ncss("2024", "05", "21", "00").url == known
    assert opened == []


def test_ncep_fnl_finds_moved_files_through_the_catalog(monkeypatch, capsys):
    model_data, moved, opened = fake_ncar(monkeypatch, set())
    _FakeNCSS.served = {moved + "gdas1.fnl0p25.2024052100.f00.grib2"}
    assert model_data._ncep_fnl_ncss("2024", "05", "21", "00").url == moved + "gdas1.fnl0p25.2024052100.f00.grib2"
    assert opened == ["https://thredds.rda.ucar.edu/thredds/catalog/catalog.xml"]
    assert "searching NCAR's catalog" in capsys.readouterr().out


@pytest.mark.parametrize(("args", "message"), [
    (("2023", "05", "21", "00"), "no NCEP-FNL data for 2023"),
    (("2024", "06", "21", "00"), "no NCEP-FNL data for 2024-06"),
    (("2024", "05", "21", "01"), "no NCEP-FNL analysis for 2024-05-21 01Z"),
])
def test_ncep_fnl_says_what_the_catalog_is_missing(monkeypatch, args, message):
    model_data, _, _ = fake_ncar(monkeypatch, set())
    with pytest.raises(ValueError, match=message):
        model_data._ncep_fnl_ncss(*args)


def test_ncep_fnl_errors_when_the_dataset_is_gone(monkeypatch):
    model_data, _, _ = fake_ncar(monkeypatch, set(), title="d083002 NCEP FNL Operational 1 Degree")
    with pytest.raises(ValueError, match="no longer lists a 'GDAS/FNL 0.25' dataset"):
        model_data._ncep_fnl_ncss("2024", "05", "21", "00")


def test_ncep_fnl_errors_when_the_listed_file_is_empty(monkeypatch):
    model_data, _, _ = fake_ncar(monkeypatch, set())
    with pytest.raises(ValueError, match="its subset service returned nothing"):
        model_data._ncep_fnl_ncss("2024", "05", "21", "00")


def test_get_model_data_ncep_reports_why_it_failed(monkeypatch):
    fake_ncar(monkeypatch, set())
    with pytest.raises(ValueError, match="NCEP-FNL data access failed: NCAR's catalog has no NCEP-FNL analysis for 2024-05-21 01Z"):
        spy.get_model_data("ncep", [35.2, -97.4], "2024", "05", "21", "01", hush=True)
