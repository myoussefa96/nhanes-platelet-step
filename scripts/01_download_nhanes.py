# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "requests>=2.32",
# ]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from time import sleep

import requests


BASE_URL = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public"
OUTPUT_DIR = Path(__file__).resolve().parents[1] / "nhanes_data" / "raw"

MAX_WORKERS = 4
MAX_RETRIES = 3
TIMEOUT = 120

FILES = {
    1999: ["DEMO", "LAB18", "LAB25"],
    2001: ["DEMO_B", "L40_B", "L25_B"],
    2003: ["DEMO_C", "L40_C", "L25_C"],
    2005: ["DEMO_D", "BIOPRO_D", "CBC_D"],
    2007: ["DEMO_E", "BIOPRO_E", "CBC_E"],
    2009: ["DEMO_F", "BIOPRO_F", "CBC_F"],
    2011: ["DEMO_G", "BIOPRO_G", "CBC_G"],
    2013: ["DEMO_H", "BIOPRO_H", "CBC_H"],
    2015: ["DEMO_I", "BIOPRO_I", "CBC_I"],
    2017: ["DEMO_J", "BIOPRO_J", "CBC_J", "LUX_J"],  # LUX_J: elastography (Step 20f)
    # 2017-March 2020 prepandemic files (Steps 17 and 25); CDC serves them from the 2017 folder
    "2017P": ["P_DEMO", "P_CBC", "P_BIOPRO", "P_ALQ", "P_HEPBD", "P_HEPC", "P_BMX", "P_BPXO", "P_BPQ"],  # waist and blood pressure (Step 17a)
}


def is_valid_xpt(path: Path) -> bool:
    """Check whether a file has a SAS Transport header."""
    if not path.is_file():
        return False

    with path.open("rb") as file:
        return file.read(13) == b"HEADER RECORD"


def download_file(year: int | str, filename: str) -> str:
    """Download a single NHANES XPT file into nhanes_data/raw/<year>/."""

    url = f"{BASE_URL}/{str(year).removesuffix('P')}/DataFiles/{filename}.xpt"

    folder = OUTPUT_DIR / str(year)
    folder.mkdir(parents=True, exist_ok=True)

    destination = folder / f"{filename}.xpt"
    temp_file = folder / f"{filename}.xpt.part"

    if is_valid_xpt(destination):
        print(f"[SKIP] {year}/{filename}.xpt")
        return "skipped"

    for attempt in range(1, MAX_RETRIES + 1):
        try:
            with requests.get(
                url,
                stream=True,
                timeout=TIMEOUT,
            ) as response:
                response.raise_for_status()

                with temp_file.open("wb") as file:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            file.write(chunk)

            if not is_valid_xpt(temp_file):
                raise ValueError("Invalid XPT file")

            temp_file.replace(destination)

            size_mb = destination.stat().st_size / (1024**2)

            print(f"[OK] {year}/{filename}.xpt ({size_mb:.2f} MB)")

            return "downloaded"

        except (requests.RequestException, OSError, ValueError) as exc:
            temp_file.unlink(missing_ok=True)

            if isinstance(exc, requests.HTTPError):
                if exc.response is not None:
                    if exc.response.status_code == 404:
                        print(f"[NOT FOUND] {url}")
                        return "failed"

            print(
                f"[ERROR] {year}/{filename}.xpt "
                f"(attempt {attempt}/{MAX_RETRIES}): {exc}"
            )

            if attempt < MAX_RETRIES:
                sleep(2**attempt)

    return "failed"


def main() -> None:
    tasks = [
        (year, filename) for year, filenames in FILES.items() for filename in filenames
    ]

    print("=" * 60)
    print("NHANES Data Downloader")
    print("=" * 60)
    print(f"Files:   {len(tasks)}")
    print(f"Workers: {MAX_WORKERS}")
    print(f"Output:  {OUTPUT_DIR}")
    print("=" * 60)

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
        results = list(
            executor.map(
                lambda task: download_file(*task),
                tasks,
            )
        )

    print("\n" + "=" * 60)
    print("DOWNLOAD SUMMARY")
    print("=" * 60)
    print(f"Total:      {len(tasks)}")
    print(f"Downloaded: {results.count('downloaded')}")
    print(f"Skipped:    {results.count('skipped')}")
    print(f"Failed:     {results.count('failed')}")
    print(f"Directory:  {OUTPUT_DIR}")
    print("=" * 60)

    if "failed" in results:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
