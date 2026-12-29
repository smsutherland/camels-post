import os
from collections.abc import Callable, Collection, Sequence
from dataclasses import KW_ONLY, InitVar, dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal, TypeAlias

if TYPE_CHECKING:
    import numpy as np


@dataclass(slots=True)
class Cosmology:
    om: float
    ob: float
    ol: float
    h: float
    boxsize: float  # comoving Mpc


GadgetConversion: TypeAlias = Callable[[Path], Any]
Softening: TypeAlias = Callable[[int, bool], float]
GetSnapshot: TypeAlias = Callable[[int | Literal["IC"]], str | os.PathLike[str]]
GetField: TypeAlias = Callable[[Path], "Field"]
GetCosmology: TypeAlias = Callable[[], Cosmology]


def already_gadget(_: Path) -> None:
    """
    `GadgetConversion` function which implies that the snapshots are already in a gadget-hdf5 style.
    """


@dataclass(slots=True)
class CamelsPostConfig:
    num_snaps: InitVar[Sequence[int] | int]
    "foo"
    get_snapshot: InitVar[GetSnapshot]
    get_gadget_snapshot: InitVar[GetSnapshot]

    get_cosmology: GetCosmology
    snap_nums: Sequence[int] = field(init=False)
    gadget_conversion: GadgetConversion = already_gadget
    clean_gadget_snaps: bool = False
    nbody: bool = False

    _: KW_ONLY
    subfind: "SubfindConfig | None" = None
    sublink: "SublinkConfig | None" = None
    rockstar: "RockstarConfig | None" = None
    consistent_trees: "ConsistentTreesConfig | None" = None
    cmd2d: "CMD2DConfig | None" = None
    cmd3d: "CMD3DConfig | None" = None
    pk: "PkConfig | None" = None
    disperse: "DisperseConfig | None" = None

    # Using a dictionary lets us handle cases where some snapshots are already gone.
    snaps_original: dict[int, Path] = field(init=False)
    ic_original: Path = field(init=False)
    snaps_gadget: dict[int, Path] = field(init=False)
    ic_gadget: Path = field(init=False)

    def __post_init__(
        self,
        num_snaps: Sequence[int] | int,
        get_snapshot: GetSnapshot,
        get_gadget_snapshot: GetSnapshot,
    ):
        if isinstance(num_snaps, int):
            self.snap_nums = list(range(num_snaps))
        else:
            self.snap_nums = num_snaps

        if self.subfind is not None and self.subfind.snap_nums is None:
            self.subfind.snap_nums = self.snap_nums

        if self.rockstar is not None and self.rockstar.snap_nums is None:
            self.rockstar.snap_nums = self.snap_nums

        if self.sublink is not None:
            if self.subfind is None:
                raise ValueError("Cannot run Sublink without running Subfind")
            self.sublink.subfind = self.subfind

        if self.disperse is not None:
            if self.subfind is None:
                raise ValueError("Cannot run DisPerSE without running Subfind")
            self.disperse.subfind = self.subfind

        if self.consistent_trees is not None:
            if self.rockstar is None:
                raise ValueError("Cannot run consistent-trees without running Rockstar")
            self.consistent_trees.rockstar = self.rockstar

        for config in [
            self.subfind,
            self.sublink,
            self.rockstar,
            self.consistent_trees,
            self.cmd2d,
            self.cmd3d,
            self.pk,
            self.disperse,
        ]:
            if config is not None:
                config.parent = self

        self.snaps_original = {n: Path(get_snapshot(n)) for n in self.snap_nums}
        self.ic_original = Path(get_snapshot("IC"))
        self.snaps_gadget = {n: Path(get_gadget_snapshot(n)) for n in self.snap_nums}
        self.ic_gadget = Path(get_gadget_snapshot("IC"))


@dataclass(slots=True)
class SubfindConfig:
    arepo_dir: InitVar[str | os.PathLike[str]]
    softening: Softening

    snap_nums: Sequence[int] | None = None
    num_tasks: int = 32
    output_dir: Path = Path("subfind")
    modules: Sequence[str] = field(default_factory=list)
    parameter_overrides: dict[str, str] = field(default_factory=dict)

    parent: CamelsPostConfig = field(init=False)
    arepo_prefix: Path = field(init=False)

    def __post_init__(self, arepo_dir):
        self.arepo_prefix = Path(arepo_dir)


@dataclass(slots=True)
class SublinkConfig:
    parent: CamelsPostConfig = field(init=False)
    subfind: SubfindConfig = field(init=False)
    sublink_prefix: Path = field(init=False)

    sublink_dir: InitVar[str | os.PathLike[str]]
    output_dir: Path = Path("sublink")
    gal_output_dir: Path = Path("sublink_gal")
    modules: Sequence[str] = field(default_factory=list)

    def __post_init__(self, sublink_dir):
        self.sublink_prefix = Path(sublink_dir)


@dataclass(slots=True)
class RockstarConfig:
    parent: CamelsPostConfig = field(init=False)
    rockstar_prefix: Path = field(init=False)

    rockstar: InitVar[str | os.PathLike[str]]

    snap_nums: Sequence[int] | None = None
    output_dir: Path = Path("rockstar")
    num_cpus: int = 16
    modules: Sequence[str] = field(default_factory=list)

    def __post_init__(self, rockstar):
        self.rockstar_prefix = Path(rockstar)


@dataclass(slots=True)
class ConsistentTreesConfig:
    parent: CamelsPostConfig = field(init=False)
    rockstar: RockstarConfig = field(init=False)
    consistent_trees_prefix: Path = field(init=False)

    consistent_trees_dir: InitVar[str | os.PathLike[str]]
    modules: Sequence[str] = field(default_factory=list)

    def __post_init__(self, consistent_trees_dir):
        self.consistent_trees_prefix = Path(consistent_trees_dir)


@dataclass(slots=True)
class Field:
    coordinates: "np.ndarray[tuple[int, int], np.dtype[np.floating]]"  # Mpc/h
    radii: "np.ndarray[tuple[int], np.dtype[np.floating]]"  # Mpc/h
    quantity: "np.ndarray[tuple[int], np.dtype[np.floating]]"
    divide_by: str | None = None
    output: bool = True


@dataclass(slots=True)
class CMD2DConfig:
    parent: CamelsPostConfig = field(init=False)

    grid: int
    splits: int
    fields: dict[str, GetField]

    r_divisions: int = 20
    tracers: int = 1000
    num_cpus: int = 16
    snapshots: Collection[int] = field(default_factory=list)
    redshifts: Collection[float] = field(default_factory=list)
    output_dir: Path = Path("CMD/2D_Maps")

    def __post_init__(self):
        if self.snapshots and self.redshifts:
            raise ValueError("Cannot set snapshot numbers and redshifts in CMD2DConfig")
        if not self.snapshots and not self.redshifts:
            raise ValueError(
                "Must set either snapshot numbers or redshifts in CMD2DConfig"
            )


@dataclass(slots=True)
class CMD3DConfig:
    parent: CamelsPostConfig = field(init=False)
    grids: Collection[int] = field(init=False)

    grid: InitVar[int | Collection[int]]
    fields: dict[str, GetField]

    num_cpus: int = 16
    snapshots: Collection[int] = field(default_factory=list)
    redshifts: Collection[float] = field(default_factory=list)
    output_dir: Path = Path("CMD/3d_Grids")

    def __post_init__(self, grid):
        if self.snapshots and self.redshifts:
            raise ValueError(
                "Cannot set snapshot numbers *and* redshifts in CMD3DConfig"
            )
        if not self.snapshots and not self.redshifts:
            raise ValueError(
                "Must set either snapshot numbers or redshifts in CMD3DConfig"
            )

        if isinstance(grid, int):
            self.grids = [grid]
        else:
            self.grids = grid


@dataclass(slots=True)
class PkConfig:
    parent: CamelsPostConfig = field(init=False)

    output_dir: Path = Path("Pk")
    grid: int | None = None
    num_cpus: int = 4


@dataclass(slots=True)
class DisperseConfig:
    parent: CamelsPostConfig = field(init=False)
    subfind: SubfindConfig = field(init=False)

    disperse_dir: InitVar[str | os.PathLike[str]]
    disperse_prefix: Path = field(init=False)
    modules: Sequence[str] = field(default_factory=list)

    grid: int = 256
    cut: float = 500
    sigma: int = 2

    num_cpus: int = 16

    output_dir: Path = Path("DisPerSE")

    def __post_init__(self, disperse_dir):
        self.disperse_prefix = Path(disperse_dir)
