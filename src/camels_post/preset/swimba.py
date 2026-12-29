import math
from pathlib import Path
from typing import Literal

import h5py
import joblib
import numpy as np
import yaml
from scipy.spatial import KDTree

from camels_post import (
    CamelsPostConfig,
    CMD2DConfig,
    CMD3DConfig,
    ConsistentTreesConfig,
    DisperseConfig,
    Field,
    PkConfig,
    RockstarConfig,
    SubfindConfig,
    SublinkConfig,
)
from camels_post.config import Cosmology
from camels_post.preset.conversion import gadget2hdf5, swift2gadget


def _get_snapshot(snap: int | Literal["IC"]) -> Path:
    if snap == "IC":
        return Path("ICs/ics")
    else:
        return Path(f"snaps/snapshot_{snap:04d}.hdf5")


def _get_gadget(snap: int | Literal["IC"]) -> Path:
    if snap == "IC":
        return Path("gadget/ic.hdf5")
    else:
        return Path(f"gadget/snapshot_{snap:03d}.hdf5")


def _get_cosmology() -> Cosmology:
    om = math.nan
    ob = math.nan
    h = math.nan
    boxsize = math.nan
    with open("ICs/2LPT.param") as f:
        for line in f:
            try:
                param, value = line.split(maxsplit=1)
                value = value.rstrip()
            except ValueError:
                continue
            if param == "Omega":
                om = float(value)
            elif param == "OmegaBaryon":
                ob = float(value)
            elif param == "HubbleParam":
                h = float(value)
            elif param == "Box":
                boxsize = float(value) / 1000
    return Cosmology(om, om, 1 - om - ob, h, boxsize)


def _convert(file: Path):
    if not Path("gadget").exists():
        Path("gadget").mkdir(exist_ok=True)

    if file.name == "ic.hdf5":
        dst = Path("./gadget/ic.hdf5")
        gadget2hdf5(file, dst)
    else:
        number = file.name[-9:-5]
        dst = Path(f"./gadget/snapshot_{number:03d}.hdf5")
        swift2gadget(file, dst)


def _get_softening(ptype: int, comoving: bool):
    if comoving:
        name = "comoving_"
    else:
        name = "max_physical_"

    if ptype in (1, 2):
        name += "DM"
    else:
        name += "baryon"

    name += "_softening"

    with open("params.yml") as f:
        params = yaml.load(f, yaml.Loader)
    softening: float = params["Gravity"][name]  # Mpc
    h: float = params["Cosmology"]["h"]
    softening *= 1000 * h  # kpc/h
    return softening


def _get_boxsize(snap: Path):
    with h5py.File(snap) as f:
        boxsize: float = f["Header"].attrs["BoxSize"][:].mean()  # Mpc
        h: float = f["Cosmology"].attrs["h"][0]
    boxsize *= 1000 * h  # kpc/h
    return boxsize


def _get_radii(
    positions: np.ndarray[tuple[int, int], np.dtype[np.floating]],
    boxsize: float,
    chunk_size=2**23,
) -> np.ndarray[tuple[int], np.dtype[np.floating]]:
    tree = KDTree(positions, boxsize=boxsize)
    x = 0
    n = positions.shape[0]
    radii = np.empty((n,), positions.dtype)
    while x < n:
        slice = np.s_[x : min(x + chunk_size, n)]
        chunk = positions[slice]
        radii[slice] = tree.query(chunk, 32 + 1, workers=joblib.cpu_count())[0][:, -1]
        x += chunk_size
    return radii


def _mtot_field(path: Path) -> Field:
    with h5py.File(path) as f:
        h: float = f["Cosmology"].attrs["h"][0]
        boxsize: float = f["Header"].attrs["BoxSize"][:].mean() * h  # Mpc/h

        npart = f["Header"].attrs["NumPart_Total"][:]
        npart_all = np.sum(npart)

        x = np.empty((npart_all, 3))
        m = np.empty(npart_all)
        r = np.empty(npart_all)

        i = 0
        for ptype in range(len(npart)):
            if not npart[ptype]:
                continue

            slice = np.s_[i : i + npart[ptype]]

            group: h5py.Group = f[f"PartType{ptype}"]
            x[slice] = group["Coordinates"][:] * h  # Mpc/h
            x[slice] %= boxsize

            if ptype in (0, 1, 2):
                r[slice] = _get_radii(x, boxsize)  # kpc/h
            else:
                r[slice] = 0.0

            if ptype != 5:
                m[slice] = group["Masses"][:] * 1e10 * h  # Msun/h
            else:
                m[slice] = group["DynamicalMasses"][:] * 1e10 * h  # Msun/h

            i += npart[ptype]
        return Field(x, r, m)


def _get_cmd_field(
    path: Path,
    field: Literal[
        "T",
        "Z",
        "Vgas",
        "P",
        "Mgas",
        "HI",
        "ne",
        "MgFe",
        "Fe",
        "Mcdm",
        "Vcdm",
        "Mstar",
    ],
) -> Field:
    with h5py.File(path) as f:
        h: float = f["Cosmology"].attrs["h"][0]
        boxsize: float = f["Header"].attrs["BoxSize"][:].mean() * h  # Mpc/h

        if field in ("T", "Z", "Vgas", "P", "Mgas", "HI", "ne", "MgFe", "Fe"):
            ptype = 0
        elif field in ("Mcdm", "Vcdm"):
            ptype = 1
        elif field == "Mstar":
            ptype = 4

        group: h5py.Group = f[f"PartType{ptype}"]
        x: np.ndarray[tuple[int, int], np.dtype[np.floating]] = (
            group["Coordinates"][:] * h
        )  # Mpc/h
        x %= boxsize
        if ptype in (0, 1, 2):
            r = _get_radii(x, boxsize)  # kpc/h
        else:
            r = np.zeros(x.shape[0], np.float32)  # kpc/h
        m: np.ndarray[tuple[int], np.dtype[np.floating]] = (
            group["Masses"][:] * 1e10 * h
        )  # Msun/h

        match field:
            case "Vgas" | "Vcdm":
                v = np.linalg.norm(group["Velocities"][:], axis=1)  # km/s
                return Field(x, r, m * v, "M" + field[1:])
            case "MgFe":
                mg = group["ElementMassFractions"][:, 6]
                return Field(x, r, mg, "Fe")
            case "Fe":
                fe = group["ElementMassFractions"][:, 8]
                return Field(x, r, fe)
            case "T":
                t = group["Temperatures"][:]  # K
                return Field(x, r, m * t, "Mgas")
            case "Z":
                z = np.sum(group["ElementMassFractions"][:, 2:], axis=1)
                return Field(x, r, m * z, "Mgas")
            case "P":
                p = group["Pressures"][:]
                return Field(x, r, m * p, "Mgas")
            case "HI":
                hi = (
                    group["SpeciesFractions"][:, 0]
                    * group["ElementMassFractions"][:, 0]
                )
                return Field(x, r, hi * m)
            case "ne":
                m_proton = 1.6726e-27  # kg
                Msun = 1.99e30  # kg
                kpc = 3.0857e21  # cm
                factor = 1e10 * Msun / kpc**3 / m_proton
                rho = group["Densities"][:] / h**2  # (1e10 Msun/h)/(kpc/h)^3
                gas_electron = group["ElectronNumberDensities"][:]
                ne = factor * 0.76 * gas_electron * rho  # electrons*h^2/cm^3
                return Field(x, r, ne)
            case "Mgas" | "Mcdm" | "Mstar":
                return Field(x, r, m)


SWIMBA = CamelsPostConfig(
    91,
    _get_snapshot,
    _get_gadget,
    _get_cosmology,
    _convert,
    True,
    subfind=SubfindConfig(
        "/mnt/home/ssutherland/codes/Arepo_subfind_v2/Arepo",
        _get_softening,
        modules=["openmpi", "hdf5/mpi", "gsl", "fftw/mpi-3", "hwloc"],
    ),
    sublink=SublinkConfig(
        "/mnt/home/ssutherland/codes/SubLink/SubLink_SHORTIDS/", modules=["hdf5"]
    ),
    rockstar=RockstarConfig(
        "/mnt/ceph/users/camels/Codes/rockstar-galaxies",
        modules=["hdf5/1.10"],
    ),
    consistent_trees=ConsistentTreesConfig(
        "/mnt/ceph/users/camels/Codes/consistent-trees/"
    ),
    cmd2d=CMD2DConfig(
        256,
        5,
        {
            "Mtot": _mtot_field,
            "T": lambda path: _get_cmd_field(path, "T"),
            "Z": lambda path: _get_cmd_field(path, "Z"),
            "Vgas": lambda path: _get_cmd_field(path, "Vgas"),
            "P": lambda path: _get_cmd_field(path, "P"),
            "Mgas": lambda path: _get_cmd_field(path, "Mgas"),
            "HI": lambda path: _get_cmd_field(path, "HI"),
            "ne": lambda path: _get_cmd_field(path, "ne"),
            "MgFe": lambda path: _get_cmd_field(path, "MgFe"),
            "Fe": lambda path: _get_cmd_field(path, "Fe"),
            "Mcdm": lambda path: _get_cmd_field(path, "Mcdm"),
            "Vcdm": lambda path: _get_cmd_field(path, "Vcdm"),
            "Mstar": lambda path: _get_cmd_field(path, "Mstar"),
        },
        redshifts=[0],
    ),
    cmd3d=CMD3DConfig(
        [128, 256, 512],
        {
            "Mtot": _mtot_field,
            "T": lambda path: _get_cmd_field(path, "T"),
            "Z": lambda path: _get_cmd_field(path, "Z"),
            "Vgas": lambda path: _get_cmd_field(path, "Vgas"),
            "P": lambda path: _get_cmd_field(path, "P"),
            "Mgas": lambda path: _get_cmd_field(path, "Mgas"),
            "HI": lambda path: _get_cmd_field(path, "HI"),
            "ne": lambda path: _get_cmd_field(path, "ne"),
            "MgFe": lambda path: _get_cmd_field(path, "MgFe"),
            "Fe": lambda path: _get_cmd_field(path, "Fe"),
            "Mcdm": lambda path: _get_cmd_field(path, "Mcdm"),
            "Vcdm": lambda path: _get_cmd_field(path, "Vcdm"),
            "Mstar": lambda path: _get_cmd_field(path, "Mstar"),
        },
        redshifts=[0, 0.5, 1, 1.5, 2],
    ),
    pk=PkConfig(),
    disperse=DisperseConfig(
        "/mnt/home/ssutherland/codes/DisPerSE/bin/",
        modules=["gsl"],
    ),
)

__all__ = ["SWIMBA"]
