# -*- coding: utf-8 -*-
"""
Created on Tue Jan 26 22:40:51 2021

@author: erwan


https://stackoverflow.com/questions/55610891/numpy-load-from-io-bytesio-stream
https://stupidpythonideas.blogspot.com/2014/07/three-ways-to-read-files.html

"""

import json
import os
import re
import time
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from os.path import basename, commonpath, join
from typing import Union

import numpy as np
import pandas as pd

from radis.api.hdf5 import update_pytables_to_vaex
from radis.db.hitemp_co2 import partial_download_co2_chunk
from radis.misc.config import (
    CONFIG_PATH_JSON,
    addDatabankEntries,
    getDatabankEntries,
    getDatabankList,
)
from radis.misc.warning import DatabaseAlreadyExists
from radis.tools.read_wav_index import get_key_pairs

try:
    from .dbmanager import DatabaseManager
    from .hdf5 import DataFileManager
    from .hitranapi import (
        columns_2004,
        parse_global_quanta,
        parse_hitran_file,
        parse_local_quanta,
        post_process_hitran_data,
    )
    from .tools import (
        _create_dtype,
        _create_dtype_skipping_never_used_strings,
        _drop_never_used_string_columns,
        _get_linereturnformat,
        _ndarray2df,
        _read_hitran_file,
        replace_PQR_with_m101,
    )
except ImportError:  # ran from here
    if __name__ == "__main__":  # running from this file, as a script
        from radis.api.dbmanager import DatabaseManager
        from radis.api.hdf5 import DataFileManager
        from radis.api.hitranapi import (
            columns_2004,
            parse_global_quanta,
            parse_local_quanta,
        )
        from radis.io.tools import (
            _create_dtype,
            _create_dtype_skipping_never_used_strings,
            _drop_never_used_string_columns,
            _get_linereturnformat,
            _ndarray2df,
            _read_hitran_file,
            replace_PQR_with_m101,
        )
    else:
        raise

from radis.db import MOLECULES_LIST_NONEQUILIBRIUM
from radis.misc.database_progress import DatabaseProgressPrinter
from radis.misc.progress_bar import ProgressBar

HITEMP_MOLECULES = ["H2O", "CO2", "N2O", "CO", "CH4", "NO", "NO2", "OH"]


def read_config():
    """
    Load the RADIS configuration from the JSON file.

    Returns
    -------
    dict
        The configuration dictionary loaded from CONFIG_PATH_JSON,
        or an empty dictionary if the file does not exist.
    """
    if os.path.exists(CONFIG_PATH_JSON):
        try:
            with open(CONFIG_PATH_JSON, "r") as f:
                config = json.load(f)
        except json.JSONDecodeError as e:
            warnings.warn(
                f"RADIS config file {CONFIG_PATH_JSON} is corrupted and could not be read ({e}). Ignoring it.",
                UserWarning,
            )
            config = {}
    else:
        config = {}
    return config


def keep_only_relevant(
    inputfiles, wavenum_min=None, wavenum_max=None, verbose=True
) -> Union[list, float, float]:
    """Parser file names for ``wavenum_format`` (min and max) and only keep
    relevant files if the requested range is ``[wavenum_min, wavenum_max]``

    Returns
    -------
    relevant: list of relevant files
    files_wmin, files_wmax: (float, float) : wavenum min & max of relevant range
    """
    wavenum_format = r"\d{5}"
    relevantfiles = []
    files_wmin = np.inf
    files_wmax = 0
    for filepath in inputfiles:
        file = basename(filepath)
        fname_wmin, fname_wmax = re.findall(wavenum_format, file)
        relevant = False
        if wavenum_min is not None and wavenum_max is not None:
            if (float(fname_wmax) > wavenum_min) and (float(fname_wmin) < wavenum_max):
                # strict '>' :  we exclude "CO2-02_02250-02500_HITEMP2010.h5'" if calculating 2500 - 3000 cm-1
                # strict '<' :  we exclude "CO2-02_03000-03250_HITEMP2010.h5" if calculating 2500 - 3000 cm-1
                relevant = True
        elif wavenum_min is not None:
            if float(fname_wmax) > wavenum_min:
                # strict '>' :  we exclude "CO2-02_02250-02500_HITEMP2010.h5'" if calculating 2500 - 3000 cm-1
                relevant = True
        elif wavenum_max is not None:
            if float(fname_wmin) < wavenum_max:
                # strict '<' :  we exclude "CO2-02_03000-03250_HITEMP2010.h5" if calculating 2500 - 3000 cm-1
                relevant = True
        else:
            relevant = True
        if relevant:
            relevantfiles.append(filepath)
            files_wmin = min(float(fname_wmin), files_wmin)
            files_wmax = max(float(fname_wmax), files_wmax)

    if verbose and relevantfiles != []:
        if len(relevantfiles) > 1:
            folder = commonpath(relevantfiles)
            # file_list = [x.replace(folder+'\\', '') for x in relevantfiles]
            # print(f"In {folder} keep only relevant input files: {file_list}")
            print(f"In ``{folder}`` keep only relevant input files:")
            for file in relevantfiles:
                print(file.replace(folder + "\\", ""))
        else:
            print(f"Keep only relevant input file: {relevantfiles}")

    return relevantfiles, files_wmin, files_wmax


def get_recent_hitemp_database_year(molecule):
    """Retrieve the most recent available database year from the hitran website.

    Parameters
    ----------
    molecule: str

    Returns
    -------
    str
        The year of the latest available database.

    Examples
    --------
    Get the latest database year for CO2 from HITEMP :
    ::

        year = get_recent_hitemp_database_year("CO2")
        >>> "2024"
    """

    response = urllib.request.urlopen("https://hitran.org/hitemp/")

    text = response.read().decode()
    text = text[
        text.find(
            '<table id="hitemp-molecules-table" class="selectable-table list-table">'
        ) : text.find("</table>")
    ]
    text = re.sub(r"<!--.+?-->\s*\n", "", text)
    html_molecule = re.sub(r"(\d{1})", r"(<sub>\1</sub>)", molecule)
    text = text[
        re.search(
            "<td>(?:<strong>)?" + html_molecule + "(?:</strong>)?</td>", text
        ).start() :
    ]
    lines = text.splitlines()

    recent_database = str(
        re.findall(r"<td[^>]*>\s*(?:<strong>)?(\d{4})(?:</strong>)?\s*</td>", lines[6])[
            0
        ]
    )

    return recent_database


# %%
def get_last(b):
    """Get non-empty lines of a chunk b, parsing the bytes."""
    element_length = np.vectorize(lambda x: len(x.__str__()))(b)
    non_zero = element_length > element_length[-1]
    threshold = non_zero.argmin() - 1
    assert (non_zero[: threshold + 1] == 1).all()
    assert (non_zero[threshold + 1 :] == 0).all()
    return b[non_zero]


def running_in_spyder():
    """Check if the console is running within Spyder."""
    return "SPYDER_ARGS" in os.environ


def _can_prompt_for_input():
    """Return True when interactive input prompts are expected to work."""
    import sys

    if running_in_spyder():
        return True

    # Most terminal launches (shell, VS Code terminal, etc.)
    stdin = getattr(sys, "stdin", None)
    if stdin is not None and hasattr(stdin, "isatty") and stdin.isatty():
        return True

    # IPython/Jupyter-like frontends are interactive even when stdin isn't a TTY.
    try:
        from IPython import get_ipython

        return get_ipython() is not None
    except Exception:
        return False


def _prompt_password(user):
    """
    Prompts the user for a password securely and handels input if spyder is used.

    Parameters
    ----------
    user : str
        Email.

    Returns
    -------
    text : str
        User input password.
    """
    if running_in_spyder():
        try:
            from PyQt5.QtCore import QCoreApplication
            from PyQt5.QtWidgets import QApplication, QInputDialog, QLineEdit

            app = QCoreApplication.instance()
            if app is None:
                app = QApplication([])

            text, ok = QInputDialog.getText(
                None, "Credential", f"User {user}:", QLineEdit.Password
            )
            if ok and text:
                return text
            raise ValueError(
                "The dialog window was probably closed or left empty. Please enter a valid password."
            )
        except ModuleNotFoundError:
            raise ImportError(
                "You are using Spyder; please install PyQt5 with `pip install PyQt5` to use the password prompt."
            )
    else:
        # If not using spyder use getpass
        from getpass import getpass

        return getpass(f"Enter password for {user}: ")


def setup_credentials():
    """Set up HITRAN credentials and store them in .env file."""
    # Check if running on ReadTheDocs or Travis CI environment
    is_rtd = os.environ.get("READTHEDOCS", "").lower() == "true"
    is_travis = os.environ.get("TRAVIS", "").lower() == "true"
    is_github_action = os.environ.get("GITHUB_ACTIONS", "").lower() == "true"
    is_pytest = os.environ.get("PYTEST_CURRENT_TEST")

    # compatibly with old versions
    email = os.environ.get("HITRAN_EMAIL")
    password = os.environ.get("HITRAN_PASSWORD")

    if (is_rtd or is_travis or is_github_action) and not email:
        # In CI/CD environments, only use environment variables
        warnings.warn(
            "Warning: HITRAN_EMAIL not set in environment variables",
            UserWarning,
        )
    if (is_rtd or is_travis or is_github_action) and not password:
        # In CI/CD environments, only use environment variables
        warnings.warn(
            "Warning: HITRAN_PASSWORD not set in environment variables",
            UserWarning,
        )

    if (not email or not password) and not (is_rtd or is_travis or is_github_action):
        # In normal usage, fall back to prompt if environment variables not set

        if is_pytest:
            raise OSError(
                "HITRAN_EMAIL and/or HITRAN_PASSWORD environment variables are not set, and the script is running in a non-interactive environment (e.g. captured stdin in pytest). Please set the environment variables or run with 'pytest -s' to allow interactive input."
            )

        if _can_prompt_for_input():
            email = input("Enter HITRAN email: ")
            password = _prompt_password(email)
        else:
            raise OSError(
                "HITRAN_EMAIL and/or HITRAN_PASSWORD environment variables are not set, and the script is running in a non-interactive environment. Please run in an interactive environment or a normal console to allow input prompts."
            )

    return email, password


def get_encryption_key():
    """Get or create encryption key for HITRAN credentials"""
    from cryptography.fernet import Fernet

    # Read existing radis.json
    config = read_config()

    # Check if encryption key exists
    if "credentials" in config and "ENCRYPTION_KEY" in config["credentials"]:
        return config["credentials"]["ENCRYPTION_KEY"].encode()
    else:
        # Generate a new key
        key = Fernet.generate_key()

        # Add credentials section if it doesn't exist
        if "credentials" not in config:
            config["credentials"] = {}

        # Store the key
        config["credentials"]["ENCRYPTION_KEY"] = key.decode()

        # Write back to radis.json
        with open(CONFIG_PATH_JSON, "w") as f:
            json.dump(config, f, indent=4)

        # Set restrictive permissions
        os.chmod(CONFIG_PATH_JSON, 0o600)

        return key


def encrypt_password(password):
    """Encrypt password using Fernet symmetric encryption"""
    from cryptography.fernet import Fernet

    key = get_encryption_key()
    f = Fernet(key)
    return f.encrypt(password.encode()).decode()


def decrypt_password(encrypted_password):
    """Decrypt password using Fernet symmetric encryption"""
    from cryptography.fernet import Fernet

    key = get_encryption_key()
    f = Fernet(key)
    return f.decrypt(encrypted_password.encode()).decode()


def store_credentials(email, password):
    """Store HITRAN credentials in radis.json file with encrypted email and password"""
    # Encrypt both email and password before storing
    encrypted_email = encrypt_password(email)  # reuse same encryption function
    encrypted_password = encrypt_password(password)

    # Read existing radis.json
    config = read_config()

    # Add credentials section if it doesn't exist
    if "credentials" not in config:
        config["credentials"] = {}

    # Store encrypted credentials
    config["credentials"]["HITRAN_EMAIL"] = encrypted_email
    config["credentials"]["HITRAN_PASSWORD"] = encrypted_password

    print(
        f"Your HITRAN credentials will be saved securely in {CONFIG_PATH_JSON}. You can delete the credentials section if you wish but you will have to prompt your credentials at next download.\n"
    )

    # Write back to radis.json
    with open(CONFIG_PATH_JSON, "w") as f:
        json.dump(config, f, indent=4)

    # Set restrictive permissions
    os.chmod(CONFIG_PATH_JSON, 0o600)


def login_to_hitran(verbose=False):
    """Login to HITRAN using stored credentials from radis.json or prompt if not available"""
    login_url = "https://hitran.org/login/"

    import requests

    session = requests.Session()

    class LoginError(Exception):
        """Custom exception for login errors"""

        pass

    def attempt_login(email, password):
        """Attempt to login with provided credentials"""
        max_retries = 3
        retry_codes = [429, 500, 502, 503, 504]  # common retryable status codes
        retry_delay = 1  # initial retry delay in seconds

        for attempt in range(max_retries):
            try:
                # Get CSRF token
                response = session.get(login_url)
                response.raise_for_status()  # Raise an exception for 4xx or 5xx status codes
                break  # everything worked well, moving on
            except requests.exceptions.HTTPError as exc:
                code = exc.response.status_code
                if code in retry_codes:
                    # retry after a delay
                    warning_msg = (
                        f"HITRAN login failed due to {exc} (status code {code}). "
                        f"Waiting {retry_delay} seconds and trying again (attempt {attempt + 1}/{max_retries})."
                    )
                    if attempt == max_retries - 1:
                        warning_msg += "\nLAST ATTEMPT"
                    print(warning_msg)
                    time.sleep(retry_delay)
                    retry_delay *= 2  # exponential backoff
                else:
                    # raise a more explicit error
                    raise LoginError(
                        f"HITRAN login failed due to {exc} (status code {code}). "
                        f"Please check your credentials in {CONFIG_PATH_JSON} and try again."
                    )
            except requests.exceptions.RequestException as exc:
                # raise a more explicit error
                raise LoginError(
                    f"HITRAN login failed due to a request error: {exc}. "
                    "Please check your network connection and try again."
                )

        from bs4 import BeautifulSoup

        soup = BeautifulSoup(response.text, "html.parser")
        csrf = soup.find("input", {"name": "csrfmiddlewaretoken"})["value"]

        login_data = {
            "csrfmiddlewaretoken": csrf,
            "email": email,
            "password": password,
        }

        headers = {
            "Referer": login_url,
            "Origin": "https://hitran.org",
            "Cookie": f"csrftoken={csrf}",
        }

        login_response = session.post(
            login_url, data=login_data, headers=headers, allow_redirects=False
        )
        login_response.raise_for_status()  # Raise an exception for 4xx or 5xx status codes

        return login_response, session

    def is_login_successful(response):
        """Check if login was successful by looking for specific elements"""
        return response.status_code == 302 or "Logout" in response.text

    # Check if credentials exist in radis.json
    config = read_config()
    if config:
        # compatiplty with old versions
        if "credentials" in config:
            if config["credentials"].get("HITRAN_EMAIL"):
                encrypted_email = config["credentials"].get("HITRAN_EMAIL")
                config["credentials"]["HITRAN_EMAIL"] = encrypted_email
                # Save
                with open(CONFIG_PATH_JSON, "w") as f:
                    json.dump(config, f, indent=4)
            else:
                encrypted_email = config["credentials"].get("HITRAN_EMAIL")
            encrypted_password = config["credentials"].get("HITRAN_PASSWORD")

            if encrypted_email and encrypted_password:
                try:
                    # Decrypt both email and password
                    email = decrypt_password(encrypted_email)
                    password = decrypt_password(encrypted_password)

                    login_response, session = attempt_login(email, password)
                    if is_login_successful(login_response):
                        if verbose:
                            print("***Successful login to HITRAN***")
                        return session
                except Exception as e:
                    if verbose:
                        print(f"Error decrypting credentials: {str(e)}")
                    # Remove invalid credentials from radis.json
                    if "credentials" in config:
                        del config["credentials"]
                        with open(CONFIG_PATH_JSON, "w") as f:
                            json.dump(config, f, indent=4)
                    print(
                        "Invalid stored credentials. Please enter your HITRAN credentials again."
                    )
                    # Continue to new user flow

    # First time use or no stored credentials
    email, password = setup_credentials()
    login_response, session = attempt_login(email, password)

    # TO-DO: the function is_login_successful is likely not needed anymore due to definition of attempt_login. Still, let's keep it to make sure to fail in case of problems.
    if is_login_successful(login_response):
        if verbose:
            print("***Successful login to HITRAN***")
        store_credentials(email, password)
        return session
    else:
        raise OSError(  # Status code guide: https://www.geeksforgeeks.org/computer-networks/http-status-codes-successful-responses/
            f"HITRAN login failed.\nStatus_code of the login attempt: {login_response.status_code} \nA common mistake: please ensure you entered correct credentials from https://hitran.org/login/"
        )


def download_hitemp_file(session, file_url, output_filename, verbose=False):
    if verbose:
        print(f"Starting download from {file_url}")
    file_response = session.get(file_url, stream=True)
    if file_response.status_code == 200:
        total_size = int(file_response.headers.get("content-length", 0))
        file_size_in_GB = total_size / (1024**3)
        from radis import config

        MAX_SIZE_GB = config["WARN_LARGE_DOWNLOAD_ABOVE_X_GB"]

        if file_size_in_GB > MAX_SIZE_GB:
            warning_msg = (
                f"The total download size is {file_size_in_GB:.2f} GB, which will take time and potential a significant portion of your disk memory."
                "To prevent this warning, you can increase the limit using `radis.config['WARN_LARGE_DOWNLOAD_ABOVE_X_GB'] =  1`."
            )
            warnings.warn(warning_msg, UserWarning)

        with open(output_filename, "wb") as f:
            from tqdm import tqdm

            with tqdm(
                total=total_size,
                unit="B",
                unit_scale=True,
                unit_divisor=1024,
                desc="Downloading",
            ) as pbar:
                for chunk in file_response.iter_content(chunk_size=8192):
                    f.write(chunk)
                    pbar.update(len(chunk))

        if verbose:
            print("Download complete")
        return output_filename
    else:
        if verbose:
            print(f"Download failed: {file_response.status_code}")
        raise Warning(
            f"Failed to download {file_url}. Please download manually and place it in the following location:"
        )


def _fcache_file_name(fname, engine):

    fcache = DataFileManager(engine).cache_file(fname)

    return fcache


def _load_cache_file(fcache, engine="pytables", columns=None):
    """Load cache file if it exists and is valid."""
    # Check if cache file exists
    if not os.path.exists(fcache):
        return None

    # Start reading the cache file
    manager = DataFileManager(engine)
    df = manager.read(fcache, columns=columns, key="default")

    return df


# Rows per fixed-width parse block. Reading + quanta-parsing the file in
# bounded blocks keeps the pandas object-column expansion of the transient
# HITRAN string fields (``locu``, ``locl``, ``globu``, ``globl`` -- all dropped
# again by quanta parsing + ``drop_object_format_columns``) from ever spanning
# the whole file. Measured on a 527 MB CO2 chunk: ~4.3 GB peak RSS in one block
# vs ~1.5 GB chunked, with bit-identical output. ``ierr``, ``iref`` and
# ``lmix`` are not even read from disk: no HITEMP parser uses them, and dropping
# them from the record dtype keeps their ~0.5 GB of pandas object expansion from
# ever happening (see ``_create_dtype_skipping_never_used_strings``).
_PARSE_CHUNK_ROWS = 500_000


def _parse_hitran_file_chunked(fname, columns, parse_quanta=True, verbose=True):
    """Parse a HITRAN ``par`` file in bounded fixed-width blocks.

    Equivalent to ``parse_hitran_file`` + ``post_process_hitran_data`` for a
    CO2 block (including the isotopologue relabelling done inside
    :func:`~radis.api.tools._ndarray2df`), but reads the file in
    ``_PARSE_CHUNK_ROWS``-row blocks and fully quanta-parses each block
    before concatenating. Because only the quanta-parsed, all-numeric frames
    are accumulated, the transient string-object expansion is bounded to a
    single block at a time instead of the whole file, cutting peak memory ~3x
    with identical output. ``ierr``/``iref``/``lmix`` are never materialized.

    Written by AI.
    """
    # Detect the line-return format (same as parse_hitran_file)
    first = _read_hitran_file(fname, columns, count=1, linereturnformat="a2")
    linereturnformat = _get_linereturnformat(first, columns, fname)

    # Read the full record (same byte layout) but skip the never-used
    # ierr/iref/lmix string fields so they never expand into object columns
    full_columns = dict(columns)  # keep the full mapping for the dtype builder
    columns = _drop_never_used_string_columns(columns)
    dt = _create_dtype_skipping_never_used_strings(full_columns, linereturnformat)

    # Record width is fixed (dt.itemsize per line), so the file's line count
    # is exact: preallocate the quanta-parsed (all-numeric) columns once and
    # fill each block into its slot. This avoids keeping the per-block frames
    # as a list AND the full duplicate buffer that ``pd.concat`` would
    # allocate for the final result; the final DataFrame adopts the buffers
    # zero-copy (``copy=False``). Output is bit-identical.
    n_buf_rows = os.path.getsize(fname) // dt.itemsize
    blocks = None
    i_row = 0
    with open(fname, "rb") as f:
        while True:
            chunk = np.fromfile(f, dtype=dt, count=_PARSE_CHUNK_ROWS)
            if chunk.size == 0:
                break
            df = _ndarray2df(chunk, columns, linereturnformat, molecule="CO2")
            df = post_process_hitran_data(
                df,
                molecule="CO2",
                dataframe_type="pandas",
                parse_quanta=parse_quanta,
                verbose=verbose,
            )
            if blocks is None:
                blocks = {
                    c: np.empty(n_buf_rows, dtype=df[c].dtype) for c in df.columns
                }
            i1 = i_row + len(df)
            for c in df.columns:
                blocks[c][i_row:i1] = df[c].to_numpy()
            i_row = i1
            del chunk, df

    # Trim the unused tail rows in case the file ended on a partial block.
    if blocks is None:
        return pd.DataFrame()
    if i_row < n_buf_rows:
        blocks = {c: blocks[c][:i_row] for c in blocks}
    return pd.DataFrame(blocks, copy=False)


def parse_one_CO2_block(
    fname,
    cache=True,
    verbose=True,
    columns=None,
    engine="pytables",
    output="pandas",
    parse_quanta=True,
    wav_range=None,
):
    """
    Parse a CO2 .par file block into a DataFrame with caching support.

    Parameters
    ----------
    fname : str
        Path to the .par file
    cache : bool
        Whether to use/save cached version. Setting `cache = True` will convert and save the .par file to a .h5 or .hdf5 cache file (default True).
    verbose : bool
        Print progress messages (default True)
    engine : str
        Cache format: 'pytables' (.h5) or 'vaex' (.hdf5) (default 'pytables')
    output : str
        Output format: 'pandas' or 'vaex' (default 'pandas')
    parse_quanta : bool
        Parse quantum numbers for non-LTE calculations (default True)

    Returns
    -------
    DataFrame
        Parsed spectroscopic data
    """
    # Set default columns if None provided
    columns = columns_2004

    if output == "vaex":
        df = parse_hitran_file(fname, columns, output=output, molecule="CO2")

        df["iso"] = (
            df["iso"].replace({"0": 10, "A": 11, "B": 12}).astype(int)
        )  # in HITEMP2024, isotopologue 10, 11, 12 are 0, A, B. See Table 4 of Hargreaves et al. (2024)

        df = post_process_hitran_data(
            df,
            molecule="CO2",
            dataframe_type=output,
            parse_quanta=parse_quanta,
        )
    else:
        # Parse the file in bounded blocks to keep the transient HITRAN string
        # fields from being expanded to pandas ``object`` columns over the whole
        # file at once. This cuts the per-worker peak memory ~3x (measured
        # 4.3 -> 1.5 GB on a 527 MB chunk) with bit-identical output, which keeps
        # two parallel workers inside the Travis container's ~7.5 GB budget.
        # The isotopologue relabelling is already done inside ``_ndarray2df``.
        df = _parse_hitran_file_chunked(
            fname, columns, parse_quanta=parse_quanta, verbose=verbose
        )

    if wav_range:
        wav_min, wav_max = wav_range
        df = df[(df["wav"] >= wav_min) & (df["wav"] <= wav_max)]

    # cached file mode but cached file doesn't exist yet (else we had returned)
    if cache:
        fcache = _fcache_file_name(fname, engine)
        if verbose:
            print(f"Generating cache file {fcache}")
        try:
            manager = DataFileManager(engine)
            manager.write(fcache, df, key="default", append=False)
        except PermissionError as e:
            warnings.warn(
                f"Insufficient access rights to write to cache file: {e}. Please check file permissions. Continuing without saving to {fcache}.",
                UserWarning,
            )
            pass

    return df


def _download_single_chunk(
    start_wavno, end_wavno, out_file, session, engine, verbose=True
):
    """Download a single CO2 chunk."""
    if engine == "vaex":
        fcache = _fcache_file_name(out_file, engine)
        fcache_str = str(fcache)
        if os.path.exists(fcache_str.replace(".hdf5", ".h5")):
            update_pytables_to_vaex(fcache_str.replace(".hdf5", ".h5"))

    partial_download_co2_chunk(
        start_wavno,
        end_wavno,
        session,
        out_file,
        verbose=verbose,
    )


def _build_file_entry(par_path, wmin, wmax, engine):
    """Build a per-file metadata dict for a single CO2 chunk."""

    cache_path = str(_fcache_file_name(par_path, engine))
    today = time.strftime("%Y-%m-%d %H:%M")
    size_bytes = os.path.getsize(cache_path)

    entry = {
        "path": cache_path,
        "wavenumber_min": wmin,
        "wavenumber_max": wmax,
        "download_date": today,
        "size_mb": round(size_bytes / (1024 * 1024), 2),
        "last_used": today,
    }
    return entry


def _parse_and_cache_one_chunk(file, wav_range, kwargs):
    """Parse one CO2 chunk in a worker process and return its cache file path.

    Returning the path rather than the DataFrame keeps joblib from pickling a
    several-hundred-MB frame back into the parent process, which doubles peak
    memory. The parent reads the chunk back from disk instead.

    Returns ``None`` if the cache file could not be written (e.g. read-only
    cache directory), so that the caller parses the chunk itself.
    """
    parse_one_CO2_block(file, wav_range=wav_range, **kwargs)

    fcache = _fcache_file_name(file, kwargs["engine"])
    return str(fcache) if os.path.exists(fcache) else None


def _parse_uncached_chunks(
    uncached,
    local_paths,
    wav_pairs,
    results,
    printer,
    columns,
    engine,
    output,
    verbose,
    parallel,
):

    if uncached:
        parse_kwargs = dict(
            columns=columns, engine=engine, output=output, verbose=False
        )
        cpu_threads = os.cpu_count() or 1

        # Determine whether to use parallel processing and how many workers:
        #   parallel=True  → auto-detect worker count
        #   parallel=N (int > 1) → use exactly N workers
        #   parallel=False / parallel=0 / parallel=1 → serial
        use_parallel = False
        n_workers = 1

        if type(parallel) is bool:
            if parallel and len(uncached) > 1 and cpu_threads > 1:
                use_parallel = True
                n_workers = min(len(uncached), cpu_threads, max(4, cpu_threads // 2))
        elif isinstance(parallel, int) and parallel > 1 and len(uncached) > 1:
            use_parallel = True
            n_workers = min(parallel, len(uncached))

        if use_parallel:
            from joblib import Parallel, delayed
            from tqdm import tqdm

            try:
                fcaches = []
                with tqdm(
                    total=len(uncached), desc="Parsing chunks", disable=not verbose
                ) as pbar:
                    # `return_as="generator"` lets the bar advance as chunks are
                    # cached, instead of jumping to 100% once they all are.
                    for fcache in Parallel(n_jobs=n_workers, return_as="generator")(
                        delayed(_parse_and_cache_one_chunk)(
                            local_paths[i], wav_pairs[i], parse_kwargs
                        )
                        for i in uncached
                    ):
                        fcaches.append(fcache)
                        pbar.update(1)

                # The workers wrote the chunks to disk rather than sending them
                # back, so read them in here, one at a time.
                for idx, i in enumerate(uncached):
                    results[i] = (
                        _load_cache_file(fcaches[idx], engine=engine, columns=columns)
                        if fcaches[idx]
                        else parse_one_CO2_block(
                            local_paths[i], wav_range=wav_pairs[i], **parse_kwargs
                        )
                    )
            except MemoryError:
                raise MemoryError(
                    "Out of memory while loading HITEMP CO2 chunks in parallel "
                    f"({n_workers} workers). "
                    "Try reducing the number of workers, e.g. parallel=2, "
                    "or use serial loading with parallel=False."
                ) from None
        else:
            from tqdm import tqdm

            with tqdm(
                total=len(local_paths),
                initial=len(local_paths) - len(uncached),
                desc="Processing chunks",
                disable=not verbose,
            ) as pbar:
                for i in uncached:
                    results[i] = parse_one_CO2_block(
                        local_paths[i],
                        wav_range=wav_pairs[i],
                        **parse_kwargs,
                    )
                    pbar.update(1)
    else:
        printer.info("All files already cached.", indent=1)


def read_and_write_chunked_for_CO2(
    load_wavenum_max,
    load_wavenum_min,
    columns=None,
    isotope=None,
    engine="pytables",
    output="pandas",
    verbose=True,
    local_databases=None,
    parallel=True,
):
    """
    Download, parse and cache CO2 data chunks for specified wavenumber range.
    
    Parameters
    ----------
    load_wavenum_min, load_wavenum_max : float
        Wavenumber range to load (cm-1)
    columns : list, optional
        Columns to include in output
    isotope : str, optional
        Isotope filter (e.g., "1", "2", "1,2")
    engine : str
        Cache format: 'pytables' or 'vaex' (default 'pytables')
    output : str
        Output format: 'pandas' or 'vaex' (default 'pandas')
    verbose : bool
        Print progress messages (default True)
    local_databases : str, optional
        Custom cache directory
    parallel : bool or int
        If ``True``, uses joblib with an auto-detected number of workers.
        If ``False`` or ``0`` or ``1``, uses serial (single-process) loading.
        If an integer N > 1, uses exactly N parallel workers. This is useful
        on memory-constrained machines where auto-detected parallelism may
        cause MemoryError (e.g. ``parallel=2``). Default ``True``.

    Returns
    -------
    tuple
        (DataFrame, list of local file paths)
    """
    # Cover the entire dataset if bounds are not provided
    if load_wavenum_min is None:
        load_wavenum_min = 0.000001  # beginning wavenumber in cm-1
    if load_wavenum_max is None:
        load_wavenum_max = 9768.202001  # last wavenumber in cm-1

    config = read_config()
    default_download_path = os.path.expanduser(config["DEFAULT_DOWNLOAD_PATH"])

    if local_databases:
        hitemp_CO2_download_path = local_databases
    else:
        hitemp_CO2_download_path = join(
            default_download_path, "hitemp", "CO2_HITEMP2024"
        )

    def _append_dataframe(df_to_append):
        """Filter isotopes and append dataframe to results."""
        if isotope is not None:
            df_to_append = df_to_append[df_to_append["iso"].isin(isotope)]
        dataframes.append(df_to_append)

    local_paths = []  # to store local paths of relevant decompressed files
    dataframes = []

    wav_pairs = get_key_pairs(load_wavenum_min, load_wavenum_max)
    session = login_to_hitran()

    # Check which files need to be downloaded
    files_to_download = []
    for start_wavno, end_wavno in wav_pairs:
        fname = f"CO2_02_{int(start_wavno):05d}-{int(end_wavno):05d}_HITEMP2024.par"
        out_decompressed_file = join(hitemp_CO2_download_path, fname)
        fcache = _fcache_file_name(out_decompressed_file, engine)

        local_paths.append(out_decompressed_file)

        if not (os.path.exists(fcache) or os.path.exists(out_decompressed_file)):
            files_to_download.append((start_wavno, end_wavno, out_decompressed_file))

    # Initialize progress printer
    printer = DatabaseProgressPrinter(
        database_name="HITEMP",
        molecule="CO2",
        verbose=verbose,
        version="2024",
    )
    printer.header(
        f"Downloading and processing {len(wav_pairs)} chunks for range {load_wavenum_min}-{load_wavenum_max} cm-1"
    )

    # Download section
    if files_to_download:
        printer.section("Download")
        files_cached = len(wav_pairs) - len(files_to_download)
        printer.download_summary(
            files_needed=len(files_to_download),
            files_total=len(wav_pairs),
            files_cached=files_cached,
        )

        # Use parallel downloads for multiple chunks
        if len(files_to_download) > 1:
            printer.info("Starting parallel downloads...", level=1, indent=1)

            cpu_threads = os.cpu_count() or 1
            max_threads = min(max(cpu_threads - 1, 1), len(files_to_download), 4)

            with ThreadPoolExecutor(max_workers=max_threads) as executor:
                futures = [
                    executor.submit(
                        _download_single_chunk,
                        start,
                        end,
                        out_file,
                        session,
                        engine,
                        verbose,
                    )
                    for (start, end, out_file) in files_to_download
                ]
                for future in as_completed(futures):
                    future.result()
        else:
            # Single chunk download - no threading overhead
            start_wavno, end_wavno, out_file = files_to_download[0]
            _download_single_chunk(
                start_wavno, end_wavno, out_file, session, engine, verbose
            )

    else:
        printer.section("Download")
        printer.info("All files already downloaded.", indent=1)

    printer.section("Caching to HDF5/H5 format")

    # Load cached chunks, collect uncached indices
    results = [None] * len(local_paths)
    uncached = []

    for i, file in enumerate(local_paths):
        cached_df = _load_cache_file(
            _fcache_file_name(file, engine), engine=engine, columns=columns
        )
        if cached_df is not None:
            results[i] = cached_df
        else:
            uncached.append(i)

    _parse_uncached_chunks(
        uncached,
        local_paths,
        wav_pairs,
        results,
        printer,
        columns,
        engine,
        output,
        verbose,
        parallel,
    )

    # Register metadata
    for i, file in enumerate(local_paths):
        _append_dataframe(results[i])
        results[i] = None  # `dataframes` holds it now; don't keep it twice
        wmin, wmax = wav_pairs[i]
        register_partial_hitemp_co2(_build_file_entry(file, wmin, wmax, engine))
        if os.path.exists(file):
            os.remove(file)

    # Combine DataFrames
    if dataframes:
        printer.info("Combining parsed data from all chunks...", indent=1)

        if output == "vaex":
            import vaex

            vaex_dataframes = []
            for df in dataframes:
                if hasattr(df, "to_pandas_df"):
                    vaex_dataframes.append(df)
                else:
                    vaex_dataframes.append(vaex.from_pandas(df))
            combined_df = vaex.concat(vaex_dataframes)
        else:
            pandas_dataframes = []
            for df in dataframes:
                if hasattr(df, "to_pandas_df"):
                    pandas_dataframes.append(df.to_pandas_df())
                else:
                    pandas_dataframes.append(df)
            combined_df = pd.concat(pandas_dataframes, ignore_index=True)
    else:
        combined_df = pd.DataFrame()

    return combined_df, local_paths


def download_and_decompress_CO2_into_df(
    local_databases=None,
    load_wavenum_min=None,
    load_wavenum_max=None,
    isotope=None,
    columns=None,
    verbose=True,
    engine="pytables",
    output="pandas",
    parallel=True,
):
    """
    This function handles downloading the HITEMP CO2 database. The full 2024 database is downloaded in smaller files of approximately 50-70 MB (500 MB decompressed chunks in h5 format), locating the appropriate data chunk based on the provided wavenumber range and reading the relevant data into a DataFrame.

    Parameters
    ----------
    load_wavenum_min : float or None, optional
        Minimum wavenumber to load from the database. If None, loads from the beginning.
    load_wavenum_max : float or None, optional
        Maximum wavenumber to load from the database. If None, loads to the end.
    verbose : bool, default True
        If True, prints progress and status messages.
    isotope: str, int or None
        load only certain isotopes : ``'2'``, ``'1,2'``, etc. If ``None``, loads everything. Default ``None``.
    columns: list of str or None
        List of columns to load from the database. If None, loads all columns. Default ``None``.
    engine : str, default "pytables"
        Engine to use for reading and writing data. Options may include "pytables".
    output : str, default "pandas"
        Output format for the data. Default is "pandas" DataFrame.
    local_databases : str or None, optional
        Directory to store/read local database files. If None, uses the default directory.
    parallel : bool or int
        If ``True``, uses joblib with an auto-detected number of workers.
        If ``False`` or ``0`` or ``1``, uses serial (single-process) loading.
        If an integer N > 1, uses exactly N parallel workers. This is useful
        on memory-constrained machines where auto-detected parallelism may
        cause MemoryError (e.g. ``parallel=2``). Default ``True``.
        
    Returns
    -------
    DataFrame or object
        The loaded data in the specified output format (default: pandas DataFrame).

    Notes
    -----
    - Requires the HITEMP CO2 database to be accessible or downloadable.
    """

    # Convert "default" engine to "pytables" for consistent caching
    if engine == "default":
        engine = "pytables"

    if isotope is not None:
        isotope = [int(i) for i in isotope.split(",")]

    original_columns = columns
    if columns is not None and "iso" not in columns:
        columns = columns + ["iso"]

    combined_df, local_files = read_and_write_chunked_for_CO2(
        load_wavenum_max,
        load_wavenum_min,
        columns=columns,
        isotope=isotope,
        engine=engine,
        output=output,
        verbose=verbose,
        parallel=parallel,
        local_databases=local_databases,
    )
    combined_df = combined_df[
        (combined_df["wav"] >= load_wavenum_min)
        & (combined_df["wav"] <= load_wavenum_max)
    ]

    if original_columns is not None and "iso" not in original_columns:
        combined_df = combined_df.drop(columns=["iso"])

    return combined_df, local_files


def register_partial_hitemp_co2(
    file_entry,
):
    """
    Register a partial HITEMP CO2 2024 download in radis.json.
    """
    databank_name = "HITEMP-CO2-2024"
    from radis import config

    today = time.strftime("%Y-%m-%d %H:%M")
    cache_path = file_entry["path"]

    # Merge with existing entry if present
    if databank_name in getDatabankList():
        existing = getDatabankEntries(databank_name)
        files_meta = existing.get("files", [])
        cache_paths = existing.get("path", [])
        existing_file = next((f for f in files_meta if f["path"] == cache_path), None)
        if existing_file is not None:
            # Update last_used for the existing file
            existing_file["last_used"] = today
        else:
            files_meta.append(file_entry)
            cache_paths.append(cache_path)
    else:
        files_meta = [file_entry]
        cache_paths = [cache_path]

    cache_paths = list(dict.fromkeys(cache_paths))

    info = f"HITEMP 2024, CO2, partial chunk download, {len(files_meta)} chunk(s)"
    entry = {
        "info": info,
        "path": cache_paths,
        "format": "hitemp-radisdb",
        "wavenumber_min": "",
        "wavenumber_max": "",
        "download_date": today,
        "files": files_meta,
    }

    old_overwrite = config["ALLOW_OVERWRITE"]
    try:
        config["ALLOW_OVERWRITE"] = True
        addDatabankEntries(databank_name, dict(entry))
    finally:
        config["ALLOW_OVERWRITE"] = old_overwrite


class HITEMPDatabaseManager(DatabaseManager):
    def __init__(
        self,
        name,
        molecule,
        local_databases,
        engine="default",
        verbose=True,
        chunksize=100000,
        parallel=True,
        database="most_recent",
    ):
        r"""
        See Also
        --------
        HITEMPDatabaseManager is compatible with Exojax :py:class:`exojax.spec.api.MdbHitemp`

        """
        super().__init__(
            name,
            molecule,
            local_databases,
            engine,
            verbose=verbose,
            parallel=parallel,
        )
        self.chunksize = chunksize
        self.downloadable = True
        self.base_url = None
        self.Nlines = None
        self.wmin = None  # available on HITEMP website. See HITEMPDatabaseManager.fetch_url_Nlines_wmin_wmax
        self.wmax = None  # available on HITEMP website. See HITEMPDatabaseManager.fetch_url_Nlines_wmin_wmax
        self.urlnames = None
        self.database = database

    def fetch_url_Nlines_wmin_wmax(self, session=None, hitemp_url="https://hitran.org"):
        r"""requires connexion"""

        molecule = self.molecule

        if (
            self.base_url is not None
            and self.Nlines is not None
            and self.wmin is not None
            and self.wmax is not None
        ):
            return self.base_url, self.Nlines, self.wmin, self.wmax
        elif self.database == "2010":
            if session is None:
                return self.base_url, 0, self.wmin, self.wmax
            base_url = (
                hitemp_url
                + "/files/HITEMP/HITEMP-2010/"
                + self.molecule
                + "_line_list/"
            )
            file_response = session.get(base_url)
            text = file_response.text

            # Parse the HTML then Extract valid file URLs
            from bs4 import BeautifulSoup

            soup = BeautifulSoup(text, "html.parser")
            table = soup.find("table")
            links = table.find_all("a", href=True)
            zip_urls = [
                hitemp_url + link["href"]
                for link in links
                if link["href"].endswith(".zip")
            ]

            # Since wmin and wmax for the 2010 version are not available on the website, we will retrieve them from the file itself.
            self.base_url, self.Nlines, self.wmin, self.wmax = (
                zip_urls[0],
                None,
                None,
                None,
            )
            return zip_urls[0], None, None, None
        else:

            response = urllib.request.urlopen(hitemp_url + "/hitemp/")

            # Alternative to return a Pandas Dataframe :
            # ... Doesnt work because missing <tr> in HITEMP website table for N2O

            # soup = BeautifulSoup(
            #         response, features="lxml"
            #     )
            # table = soup.find(lambda tag: tag.name=='table' and tag.has_attr('id') and tag['id']=="hitemp-molecules-table")

            # def tableDataText(table):
            #     """Parses a html segment started with tag <table> followed
            #     by multiple <tr> (table rows) and inner <td> (table data) tags.
            #     It returns a list of rows with inner columns.
            #     Accepts only one <th> (table header/data) in the first row.

            #     From https://stackoverflow.com/a/58274853/5622825
            #     """

            #

            #     def rowgetDataText(tr, coltag='td'): # td (data) or th (header)
            #         return [td.get_text(strip=True) for td in tr.find_all(coltag)]
            #     rows = []
            #     trs = table.find_all('tr')
            #     headerrow = rowgetDataText(trs[0], 'th')
            #     if headerrow: # if there is a header row include first
            #         rows.append(headerrow)
            #         trs = trs[1:]
            #     for tr in trs: # for every table row
            #         rows.append(rowgetDataText(tr, 'td') ) # data row

            #     df = pd.DataFrame(rows[1:], columns=rows[0])
            #     df.index = df.Formula

            #     return df

            # df = tableDataText(table)

            text = response.read().decode()
            text = text[
                text.find(
                    '<table id="hitemp-molecules-table" class="selectable-table list-table">'
                ) : text.find("</table>")
            ]
            text = re.sub(r"<!--.+?-->\s*\n", "", text)  # remove commented lines
            html_molecule = re.sub(r"(\d{1})", r"(<sub>\1</sub>)", molecule)
            text = text[
                re.search(
                    "<td>(?:<strong>)?" + html_molecule + "(?:</strong>)?</td>", text
                ).start() :
            ]
            lines = text.splitlines()

            Nlines = int(re.findall(r"(\d+)", lines[3].replace("&nbsp;", ""))[0])
            wmin = int(re.findall(r"(\d+)", lines[4].replace("&nbsp;", ""))[0])
            wmax = int(re.findall(r"(\d+)", lines[5].replace("&nbsp;", ""))[0])
            url = "https://hitran.org" + re.findall(r'href="(.+?)"', lines[7])[0]

            self.base_url, self.Nlines, self.wmin, self.wmax = url, Nlines, wmin, wmax

        return url, Nlines, wmin, wmax

    def fetch_urlnames(self):
        r"""requires connection"""

        if self.urlnames is not None:
            return self.urlnames

        molecule = self.molecule

        if molecule == "H2O" or (molecule == "CO2" and self.database == "2010"):

            base_url, Ntotal_lines_expected, _, _ = self.fetch_url_Nlines_wmin_wmax()

            # response = urllib.request.urlopen(base_url)
            # response_string = response.read().decode()
            # inputfiles = re.findall(r'href="(\S+.zip)"', response_string)
            # urlnames = [join(base_url, f) for f in inputfiles]

            from radis.misc.utils import getProjectRoot

            with open(
                join(getProjectRoot(), "db", molecule, "HITRANpage_january2025.htm")
            ) as file:
                response_string = file.read()

            inputfiles = re.findall(r'href="(\S+.zip)"', response_string)
            base_url = "https://hitran.org"
            urlnames = [f"{base_url}{f}" for f in inputfiles]

        elif molecule in HITEMP_MOLECULES:
            if self.verbose:
                print("Fetching urls from HITRAN")
            session = login_to_hitran(verbose=self.verbose)
            url, Ntotal_lines_expected, _, _ = self.fetch_url_Nlines_wmin_wmax(session)
            urlnames = [url]
        else:
            raise KeyError(
                f"Please choose one of HITEMP molecules : {HITEMP_MOLECULES}. Got '{molecule}'"
            )

        self.urlnames = urlnames

        return urlnames

    def keep_only_relevant(
        self, inputfiles, wavenum_min=None, wavenum_max=None, verbose=True
    ) -> list:
        r"""For H2O, return only relevant files for given wavenumber range.

        If other molecule, return the file anyway.
        see :py:func:`radis.api.hitempapi.keep_only_relevant`"""
        if self.molecule == "H2O" or (
            self.molecule == "CO2" and self.database == "2010"
        ):
            inputfiles, _, _ = keep_only_relevant(
                inputfiles, wavenum_min, wavenum_max, verbose
            )
        return inputfiles

    def get_linereturn_format(self, opener, urlname, columns):

        with opener.open(urlname) as gfile:  # locally downloaded file
            dt = _create_dtype(
                columns, "a2"
            )  # 'a2' allocates space to get \n or \n\r for linereturn character
            b = np.zeros(1, dtype=dt)
            try:
                gfile.readinto(b)
            except EOFError as err:
                raise ValueError(
                    f"End of file while parsing file {opener.abspath(urlname)}. May be due to download error. Delete file ?"
                ) from err
            linereturnformat = _get_linereturnformat(b, columns)

        return linereturnformat

    def parse_to_local_file(
        self,
        opener,
        urlname,
        local_file,
        pbar_active=True,
        pbar_t0=0,
        pbar_Ntot_estimate_factor=None,
        pbar_Nlines_already=0,
        pbar_last=True,
    ):
        r"""Uncompress ``urlname`` into ``local_file``.
        Also add metadata

        Parameters
        ----------
        opener: an opener with an .open() command
        gfile : file handler. Filename: for info"""

        # Get linereturn (depends on OS, but file may also have been generated
        # on a different OS. Here we simply read the file to find out)
        columns = columns_2004
        chunksize = self.chunksize
        verbose = self.verbose
        molecule = self.molecule

        if not verbose:
            pbar_active = False

        linereturnformat = self.get_linereturn_format(opener, urlname, columns)

        # Read the full record (same byte layout) but skip the never-used
        # ierr/iref/lmix string fields so they never expand into object columns
        full_columns = dict(columns)  # keep the full mapping for the dtype builder
        columns = _drop_never_used_string_columns(columns)

        Nlines = 0
        Nlines_raw = 0
        Nlines_tot = Nlines + pbar_Nlines_already
        _, Ntotal_lines_expected, _, _ = self.fetch_url_Nlines_wmin_wmax()
        if pbar_Ntot_estimate_factor:
            # multiply Ntotal_lines_expected by pbar_Ntot_estimate_factor
            # (accounts for total lines divided in number of files, and
            # not all files downloaded)
            Ntotal_lines_expected = int(
                Ntotal_lines_expected * pbar_Ntot_estimate_factor
            )
        # Convert 0 to None for HITEMP 2010 (unknown total)
        if Ntotal_lines_expected == 0:
            Ntotal_lines_expected = None
        pb = ProgressBar(N=Ntotal_lines_expected, active=pbar_active, t0=pbar_t0)
        wmin = np.inf
        wmax = 0

        writer = self.get_datafile_manager()

        with opener.open(urlname) as gfile:  # locally downloaded file

            dt = _create_dtype_skipping_never_used_strings(
                full_columns, linereturnformat
            )

            if verbose:
                print(f"Download complete. Parsing {molecule} database to {local_file}")
                print(
                    "The parsing/conversion is usually very fast (e.g., HITEMP OH takes only a few seconds) but can be slightly longer in some cases (e.g., a single HITEMP 2010 CO₂ file takes about 1 minute)."
                )

            # assert not(exists(local_file))

            b = np.zeros(chunksize, dtype=dt)  # receives the HITRAN 160-character data.

            for nbytes in iter(lambda: gfile.readinto(b), 0):

                # A partial final read leaves the tail of `b` unfilled (stale
                # data when the buffer is reused), so detect it by byte count
                # rather than ``not b[-1]`` (which relied on the buffer being
                # zero-filled). Trim to the full records actually read.
                if nbytes < len(b) * dt.itemsize:
                    b = b[: nbytes // dt.itemsize]

                df = _ndarray2df(b, columns, linereturnformat, molecule=self.molecule)

                # Post-processing :
                # ... Add local quanta attributes, based on the HITRAN group
                df = parse_local_quanta(df, molecule, verbose=verbose)

                # ... Add global quanta attributes, based on the HITRAN class
                df = parse_global_quanta(df, molecule, verbose=verbose)

                # Switch 'P', 'Q', 'R' to -1, 0, 1
                if "branch" in df:
                    replace_PQR_with_m101(df)

                writer.write(local_file, df, append=True)

                wmin = np.min((wmin, df.wav.min()))
                wmax = np.max((wmax, df.wav.max()))

                # Cause wmin and wmax for 2010 version is not avalible on website
                if self.wmin is None or self.wmax is None:
                    self.wmin = wmin
                    self.wmax = wmax

                Nlines += len(df)
                Nlines_tot += len(df)
                Nlines_raw += len(b)

                if Ntotal_lines_expected is None:
                    progress_message = (
                        f"  Wavenumber range {wmin:.2f}-{wmax:.2f} cm-1 is complete."
                    )
                elif pbar_Ntot_estimate_factor is None:
                    progress_message = f"  Parsed {Nlines_tot:,} / {Ntotal_lines_expected:,} lines. Wavenumber range {wmin:.2f}-{wmax:.2f} cm-1 is completely parsed."
                else:
                    progress_message = f"  Parsed {Nlines_tot:,} / ~{Ntotal_lines_expected:,} lines (estimate). Wavenumber range {wmin:.2f}-{wmax:.2f} cm-1 is completely parsed."
                pb.update(
                    Nlines_tot,
                    message=progress_message,
                )
                # Re-use the same buffer for the next read (`df` copies the
                # record data in `_ndarray2df`, so overwriting `b` is safe).
                # A partial last block may have been trimmed above (byte count):
                # restore the full-size buffer in that case.
                if len(b) != chunksize:
                    b = np.zeros(
                        chunksize, dtype=dt
                    )  # receives the HITRAN 160-character data.
        writer.combine_temp_batch_files(local_file)  # used for vaex mode only
        if pbar_last:
            pb.done()
        else:
            print("")

        # Check number of lines is consistent
        assert Nlines == Nlines_raw

        # Add metadata
        from radis import __version__

        writer.add_metadata(
            local_file,
            {
                "wavenumber_min": wmin,
                "wavenumber_max": wmax,
                "download_date": self.get_today(),
                "download_url": urlname,
                "total_lines": Nlines_raw,
                "version": __version__,
            },
        )

        return Nlines

    def register(self, download):
        r"""register in ~/radis.json"""
        if self.is_registered():
            dict_entries = getDatabankEntries(
                self.name
            )  # just update previous register details
        else:
            dict_entries = {}

        # The "not registered" condition is included here because hitemp avoids re-downloading files if they already exist in a different format.
        if download or not self.is_registered():
            local_files, urlnames = self.get_filenames()
            info = f"HITEMP {self.molecule} lines ({self.wmin:.1f}-{self.wmax:.1f} cm-1) with TIPS-2017 (through HAPI) for partition functions"

            if self.molecule in ["CO2", "H2O"]:
                info = (
                    "(registered files will be downloaded only when required) " + info
                )

            dict_entries.update(
                {
                    "info": info,
                    "path": local_files,
                    "format": "hitemp-radisdb",
                    "wavenumber_min": self.wmin,
                    "wavenumber_max": self.wmax,
                    "download_date": self.get_today(),
                    "download_url": urlnames,
                }
            )

            # Add energy level calculation
            if self.molecule in MOLECULES_LIST_NONEQUILIBRIUM:
                dict_entries[
                    "info"
                ] += " and RADIS spectroscopic constants for rovibrational energies (nonequilibrium)"
                dict_entries["levelsfmt"] = "radis"

        try:
            super().register(dict_entries)
        except DatabaseAlreadyExists as e:
            raise Exception(
                'If you want RADIS to overwrite the existing entry for a registered databank, set the config option "ALLOW_OVERWRITE" to True.'
            ) from e


# %%

if __name__ == "__main__":

    import pytest

    print("Testing factory:", pytest.main(["../test/io/test_hitemp.py"]))
