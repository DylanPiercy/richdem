"""Run standalone GeoTIFF and optional MPI consistency tests (requires rasterio/numpy)."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import rasterio
from rasterio.transform import from_origin


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path, default=Path("build"))
    parser.add_argument("--mpi", action="store_true", help="Also test 2 and 4 local MPI ranks.")
    args = parser.parse_args()
    exe = (args.build_dir / "apps/rd_resolve_flats.exe").resolve()
    env = os.environ | {"OMP_NUM_THREADS": "2"}
    values = np.full((67, 83), 20.0)
    values[1:-1, 1:-1] = 0
    values[0, 40] = -1
    values[31, 42] = -9999
    values[9, 13] = 10
    values[-1, :] = -9999

    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        source = work / "input.tif"
        profile = {
            "driver": "GTiff", "width": values.shape[1], "height": values.shape[0],
            "count": 1, "dtype": "float64", "nodata": -9999, "crs": "EPSG:4326",
            "transform": from_origin(-5, 50, 1/3600, 1/3600),
        }
        with rasterio.open(source, "w", **profile) as ds:
            ds.write(values, 1)
        expected_path = work / "reference.tif"
        options = ["--zero-increment", "1e-12"]
        subprocess.run([str(exe), str(source), str(expected_path), *options], env=env, check=True)
        with rasterio.open(expected_path) as ds:
            expected = ds.read(1)

        def check(command, filename, tile, io_block):
            output = work / filename
            result = subprocess.run(
                [*command, str(exe), str(source), str(output), *options,
                 "--work-dir", str(work), "--tile-size", str(tile), "--validate", "1",
                 *(["--mpi", "1"] if command else [])],
                env=env | {"RICHDEM_IO_BLOCK_SIZE": str(io_block)}, check=True, timeout=120, stdout=subprocess.PIPE, text=True,
            )
            print(result.stdout, end="")
            # Each phase must report its completion exactly once, including MPI runs.
            for phase in (
                "Allocating disk-backed arrays", "Reading disk-backed DEM",
                "Classifying terrain", "Detecting flat edges", "Labelling local components",
                "Reconciling tile seams", "Global component reconciliation",
                "Away from higher terrain - propagating gradients",
                "Towards lower terrain - propagating gradients",
                "Calculating component maxima", "Writing and validating resolved DEM",
            ):
                assert result.stdout.count(f"[Flat Resolver] {phase}: completed") == 1, result.stdout
            with rasterio.open(output) as ds:
                np.testing.assert_array_equal(ds.read(1), expected)
                assert ds.nodata == -9999
                assert ds.transform == profile["transform"]
                assert ds.crs.to_epsg() == 4326

        for tile in (3, 7, 32, 128):
            check([], f"serial-{tile}.tif", tile, 16 if tile < 32 else 64)
        if args.mpi:
            for ranks in (2, 4):
                for tile in (7, 32):
                    check(["mpirun", "--oversubscribe", "-n", str(ranks)], f"mpi-{ranks}-{tile}.tif", tile, 16)
        # Exercise the public coordinator and structured progress with more
        # output blocks than workers (including incomplete edge blocks).
        conditioner = exe.with_name("rd_condition_dem.exe")
        output = work / "conditioned.tif"
        result = subprocess.run(
            [str(conditioner), str(source), str(output), "--mode", "flats",
             "--work-dir", str(work), "--workers", "4" if args.mpi else "1",
             "--tile-size", "7", "--io-block-size", "16", "--log-format", "jsonl",
             "--log-level", "debug", *options],
            env=env, check=True, timeout=120, stdout=subprocess.PIPE, text=True,
        )
        events = [json.loads(line) for line in result.stdout.splitlines()]
        assert all(event["schema"] == "richdem.conditioning.v1" for event in events)
        final = [
            event for event in events
            if event["stage"] == "Writing and validating resolved DEM" and event["event"] == "complete"
        ]
        assert len(final) == 1
        assert final[0]["completed"] == final[0]["total"] == values.size
        with rasterio.open(output) as ds:
            np.testing.assert_array_equal(ds.read(1), expected)

        assert not list(work.glob("richdem-*"))
    print("GeoTIFF flat resolution and tile/rank consistency passed.")


if __name__ == "__main__":
    main()
