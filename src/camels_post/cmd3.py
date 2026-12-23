import os
from math import pi
from pathlib import Path
from typing import overload

import h5py
import numpy as np
from joblib import Parallel, cpu_count, delayed
from MAS_library import MA  # ty: ignore[missing-module-member]

from camels_post.cmd2 import _snap_with_z
from camels_post.config import CMD3DConfig, Field

# We set OMP_NUM_THREADS before importing Voxelize because it'll read the value prior to any function being called.
os.environ["OMP_NUM_THREADS"] = str(cpu_count())
from voxelize import Voxelize


@overload
def run_cmd3(
    config: CMD3DConfig,
    grid: int,
    *,
    snapshot: int,
): ...
@overload
def run_cmd3(
    config: CMD3DConfig,
    grid: int,
    *,
    redshift: float,
): ...
def run_cmd3(
    config: CMD3DConfig,
    grid: int,
    *,
    snapshot: int | None = None,
    redshift: float | None = None,
):
    match (snapshot, redshift):
        case (None, None):
            raise ValueError("Must specify either snapshot or redshift, not both")
        case (None, z):
            snapshot = _snap_with_z(config.parent, z)
            redshift = z
        case (n, None):
            snapshot = n
            gadget = config.parent.snaps_gadget[n]
            with h5py.File(gadget) as f:
                redshift: float = f["Header"].attrs["Redshift"]
        case (_n, _z):
            raise ValueError("Must specify either snapshot or redshift")

    snapshot: Path = config.parent.snaps_original[snapshot]

    field_names = list(config.fields.keys())

    p = Parallel(n_jobs=-1)
    field_data = p(delayed(config.fields[name])(snapshot) for name in field_names)

    field_data: dict[str, Field] = {
        name: data for name, data in zip(field_names, field_data)
    }

    boxsize = config.parent.get_cosmology().boxsize

    grids = p(_generate_grid(field_data[name], grid, boxsize) for name in field_names)
    grids = {name: grids[i] for i, name in enumerate(field_names)}

    config.output_dir.mkdir(exist_ok=True, parents=True)
    for name, data in grids.items():
        if field_data[name].output:
            if (divide_by := field_data[name].divide_by) is not None:
                # Don't use /= to avoid modifying the original grid. What if something else needs it?
                data = data / grids[divide_by]
            path = config.output_dir / f"Grids_{name}_{grid}_z={redshift:.2f}.npy"
            np.save(path, data.astype(np.float32))


@delayed
def _generate_grid(field: Field, grid: int, boxsize: float):
    voxel_volume = (boxsize / grid) ** 3

    zero_radius = np.equal(field.radii, 0.0)
    nonzero_radius = ~zero_radius

    # Use the voxelize code for the non-zero
    field_density = field.quantity / (4 / 3 * pi * field.radii**3)

    with Voxelize(use_gpu=False) as v:
        output = v(
            boxsize,
            field.coordinates[nonzero_radius],
            field.radii[nonzero_radius],
            field_density[nonzero_radius],
            grid,
        )
    output *= voxel_volume

    # And use MAS_library for the zero-radius points (stars/bhs)
    MA(
        field.coordinates[zero_radius],
        output,
        boxsize,
        "NGP",
        W=field.quantity[zero_radius],
        verbose=False,
    )

    return output
