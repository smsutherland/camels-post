from itertools import product
from pathlib import Path
from typing import overload

import h5py
import numpy as np
from joblib import Parallel, delayed
from MAS_library import projected_voronoi  # ty: ignore[missing-module-member]

from camels_post.config import CamelsPostConfig, CMD2DConfig, Field


@overload
def run_cmd2(
    config: CMD2DConfig,
    *,
    snapshot: int,
): ...
@overload
def run_cmd2(
    config: CMD2DConfig,
    *,
    redshift: float,
): ...
def run_cmd2(
    config: CMD2DConfig,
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

    boundaries = np.linspace(0, boxsize, config.splits + 1)

    maps = p(
        _generate_map(
            config,
            field_data[name],
            axis,
            (boundaries[split], boundaries[split + 1]),
            boxsize,
        )
        for name, axis, split in product(field_names, (0, 1, 2), range(config.splits))
    )

    maps_dict = {}
    for i, name in enumerate(field_names):
        maps_dict[name] = np.array(
            maps[i * 3 * config.splits : (i + 1) * 3 * config.splits]
        )
    del maps

    config.output_dir.mkdir(exist_ok=True, parents=True)
    area = (boxsize / config.grid) ** 2
    for name in field_names:
        field = field_data[name]
        # Don't use /= to avoid modifying the original grid. What if something else needs it?
        if field.divide_by is not None:
            map = maps_dict[name] / maps_dict[field.divide_by]
        else:
            map = maps_dict[name] / area
        if field.output:
            np.save(
                config.output_dir / f"Maps_{name}_z={redshift:.2f}.npy",
                map.astype(np.float32),
            )


def _snap_with_z(config: CamelsPostConfig, z: float) -> int:
    best = None
    best_diff = float("inf")
    for n, s in config.snaps_gadget.items():
        with h5py.File(s) as f:
            this_z = f["Header"].attrs["Redshift"]
            if (diff := abs(z - this_z)) < best_diff:
                best_diff = diff
                best = n

    if best is None:
        raise ValueError("No snapshot with best redshift match")
    return best


@delayed
def _generate_map(
    config: CMD2DConfig,
    field: Field,
    axis: int,
    slice: tuple[float, float],
    boxsize: float,
) -> np.ndarray[tuple[int, int], np.dtype[np.float64]]:
    axis_x = (axis + 1) % 3
    axis_y = (axis + 2) % 3

    mask = (field.coordinates[:, axis] >= slice[0]) & (
        field.coordinates[:, axis] < slice[1]
    )
    coordinates = field.coordinates[:, [axis_x, axis_y]][mask]
    radii = field.radii[mask]
    quantity = field.quantity[mask]

    out = np.zeros((config.grid, config.grid), np.float64)
    projected_voronoi(
        out,
        coordinates,
        quantity,
        radii,
        0.0,
        0.0,
        boxsize,
        config.tracers,
        config.r_divisions,
        True,
        False,
    )
    return out
