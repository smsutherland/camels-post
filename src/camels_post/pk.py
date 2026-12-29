from pathlib import Path

import h5py
import joblib
import numpy as np
import pyfftw
from MAS_library import MA  # ty: ignore[missing-module-member]
from Pk_library import Pk  # ty: ignore[missing-module-member]

from camels_post.config import PkConfig


def full_pk(config: PkConfig, snapshot: Path):
    if config.grid is None:
        grid = _get_grid(snapshot)
    else:
        grid = config.grid

    with h5py.File(snapshot) as f:
        ptypes = [int(group[8:]) for group in f if group.starts_with("PartType")]
        z = f["Header"].attrs["Redshift"]

    suffix = f"z={z:.2f}.txt"

    if len(ptypes) == 0:
        return

    pk = _single_pk(snapshot, grid, ptypes)
    np.savetxt(config.output_dir / ("Pk_m_" + suffix), pk.T, delimiter="\t")

    if len(ptypes) >= 1:
        names = {0: "g", 1: "c", 4: "s", 5: "bh"}

        for p in ptypes:
            pk = _single_pk(snapshot, grid, [p])
            np.savetxt(
                config.output_dir / (f"Pk_{names.get(p, p)}_" + suffix),
                pk.T,
                delimiter="\t",
            )


def _single_pk(
    snapshot: Path, grid: int, ptypes: list[int]
) -> np.ndarray[tuple[int, int], np.dtype[np.floating]]:
    with h5py.File(snapshot) as f:
        header = f["Header"].attrs
        num_particles: int = np.sum(header["NumPart_Total"][:][ptypes])
        mass_table = header["MassTable"][:]
        boxsize = header["BoxSize"] / 1e3  # Mpc/h

        coordinates = np.empty((num_particles, 3), dtype=np.float32)
        masses = np.empty(num_particles, dtype=np.float32)

        index = 0
        for ty in ptypes:
            name = f"PartType{ty}"
            if name in f:
                group: h5py.Group = f[name]

                coords_dset: h5py.Dataset = group["Coordinates"]
                num_in_group: int = coords_dset.shape[0]
                assert index + num_in_group <= num_particles, (
                    f"Malformed snapshot! {snapshot}"
                )
                coords_dset.read_direct(
                    coordinates,
                    np.s_[0:num_in_group, 0:3],
                    np.s_[index : index + num_in_group, 0:3],
                )

                if "Masses" in group:
                    masses_dset: h5py.Dataset = group["Masses"]
                    masses_dset.read_direct(
                        masses,
                        np.s_[0:num_in_group],
                        np.s_[index : index + num_in_group],
                    )
                else:
                    # Check the mass table in the header
                    masses[index : index + num_in_group] = mass_table[ty]

                index += num_in_group

        assert index == num_particles, f"Malformed snapshot! {snapshot}"

    masses *= 1e10  # Msun / h
    coordinates /= 1e3  # Mpc / h

    density = np.zeros((grid,) * 3, dtype=np.float32)
    MA(coordinates, density, boxsize, "CIC", W=masses, verbose=False)
    density /= np.mean(density)
    density -= 1.0

    cpus = joblib.cpu_count()
    pyfftw.config.NUM_THREADS = cpus  # ty: ignore[missing-attribute]

    pk = Pk(density, boxsize, axis=0, MAS="CIC", threads=cpus, verbose=False)
    return np.array([pk.k3D, pk.Pk[:, 0]])


def _get_grid(snapshot: Path) -> int:
    with h5py.File(snapshot) as f:
        boxsize = f["Header"].attrs["BoxSize"]  # kpc/h

    # Ensure there is no ambiguity in these known cases
    known_boxes = {25000: 256, 50000: 512, 100000: 1024}
    if boxsize in known_boxes:
        return known_boxes[boxsize]

    return round(boxsize * 256 / 25000)
