import contextlib
import os
import shutil
import subprocess
import sys
from functools import partial
from pathlib import Path
from time import sleep
from typing import Literal

import sim_engine as se

from camels_post.cmd2 import run_cmd2
from camels_post.cmd3 import run_cmd3
from camels_post.config import (
    CamelsPostConfig,
    CMD2DConfig,
    CMD3DConfig,
    ConsistentTreesConfig,
    DisperseConfig,
    PkConfig,
    RockstarConfig,
    SubfindConfig,
    SublinkConfig,
    already_gadget,
)
from camels_post.disperse2hdf5 import disperse2hdf5
from camels_post.make_mesh import make_mesh
from camels_post.pk import full_pk


def mk_tasks(config: CamelsPostConfig, sim_dir: Path):
    if not sim_dir.exists():
        raise RuntimeError(f"Simulation directory `{sim_dir}` does not exist!")

    tasks = []

    if config.subfind or config.rockstar or config.pk or config.disperse:
        gadget_conversion_tasks = _mk_gadget_conversion(
            config,
            sim_dir,
        )
        tasks.extend(gadget_conversion_tasks)

    if config.subfind:
        subfind_tasks = _mk_subfind(config.subfind, sim_dir)
        for t in subfind_tasks:
            t.add_deps(gadget_conversion_tasks)
        tasks.extend(subfind_tasks)

        if config.sublink:
            sublink_tasks = _mk_sublink(config.sublink, sim_dir)
            for t in sublink_tasks:
                t.add_deps(subfind_tasks)
            tasks.extend(subfind_tasks)

        if config.disperse:
            disperse_tasks = _mk_disperse(config.disperse, sim_dir)
            for t in disperse_tasks:
                t.add_deps(subfind_tasks)
            tasks.extend(disperse_tasks)

    if config.rockstar:
        rockstar_tasks = _mk_rockstar(config.rockstar, sim_dir)
        for t in rockstar_tasks:
            t.add_deps(gadget_conversion_tasks)
        tasks.extend(rockstar_tasks)

        if config.consistent_trees:
            ct_task = _mk_consistent_trees(config.consistent_trees, sim_dir)
            ct_task.add_deps(rockstar_tasks)
            tasks.append(ct_task)

    if config.cmd2d:
        tasks.extend(_mk_cmd2d(config.cmd2d, sim_dir))

    if config.cmd3d:
        tasks.extend(_mk_cmd3d(config.cmd3d, sim_dir))

    if config.pk:
        pk_tasks = _mk_pk(config.pk, sim_dir)
        for t in pk_tasks:
            t.add_deps(gadget_conversion_tasks)
        tasks.extend(pk_tasks)

    return tasks


def _mk_gadget_conversion(
    config: CamelsPostConfig,
    sim_dir: Path,
) -> list[se.Task]:
    # Handle this built-in special case
    if config.gadget_conversion is already_gadget:
        return []

    return [
        se.PyTask(partial(config.gadget_conversion, s), cwd=sim_dir)
        for s in config.snaps_original
    ] + [se.PyTask(partial(config.gadget_conversion, config.ic_original), cwd=sim_dir)]


def _mk_subfind(config: SubfindConfig, sim_dir: Path) -> list[se.Task]:
    with contextlib.chdir(sim_dir):
        cosmology = config.parent.get_cosmology()
        softenings = {
            (ptype, comoving): config.softening(ptype, comoving)
            for ptype in range(5)
            for comoving in (True, False)
        }

        arepo_prefix = config.arepo_prefix

        arepo_parameters = {
            "Omega0": str(cosmology.om),
            "OmegaLambda": str(cosmology.ol),
            "OmegaBaryon": str(cosmology.ob),
            "HubbleParam": str(cosmology.h),
            "BoxSize": str(cosmology.boxsize * 1000),
            **{
                f"Softening{'Comoving' if comoving else 'MaxPhys'}Type{p}": str(
                    softening
                )
                for (p, comoving), softening in softenings.items()
            },
            "TreecoolFile": f"{arepo_prefix}/data/TREECOOL_fg_dec11",
            "YieldTablePath": f"{arepo_prefix}/L75TNG_Arepo_GFM_Tables/Yields/",
            "CoolingTablePath": f"{arepo_prefix}/L75TNG_Arepo_GFM_Tables/Cooling/cooling_metal_AGN_Compton_self_shielding_Rahmati12.hdf5",
            "PhotometricsTablePath": f"{arepo_prefix}/L75TNG_Arepo_GFM_Tables/Photometrics/",
            "TreecoolFileAGN": f"{arepo_prefix}/data/TREECOOL_AGN",
            "SelfShieldingFile": f"{arepo_prefix}/data/SelfShielding_Rahmati12",
            "SnapshotFileBase": "snap",
            "InitCondFile": "/dev/null",
            "WindEnergyIn1e51erg": "10.3675",
            "VariableWindVelFactor": "6.76707",
            "RadioFeedbackFactor": "0.57995",
            "RadioFeedbackReiorientationFactor": "13.9572",
            "OutputDir": ".",
            "OutputListFilename": "/dev/null",
            "ICFormat": "3",
            "SnapFormat": "3",
            "TimeLimitCPU": "398000",
            "CpuTimeBetRestartFile": "3600",
            "ResubmitOn": "0",
            "ResubmitCommand": "/dev/null",
            "MaxMemSize": "6400",
            "TimeBegin": "0.0078125",
            "TimeMax": "1",
            "ComovingIntegrationOn": "1",
            "PeriodicBoundariesOn": "1",
            "CoolingOn": "1",
            "StarformationOn": "1",
            "OutputListOn": "1",
            "TimeBetSnapshot": "0",
            "TimeOfFirstSnapshot": "0",
            "TimeBetStatistics": "0.01",
            "NumFilesPerSnapshot": "1",
            "NumFilesWrittenInParallel": "16",
            "TypeOfTimestepCriterion": "0",
            "ErrTolIntAccuracy": "0.012",
            "CourantFac": "0.3",
            "MaxSizeTimestep": "0.005",
            "MinSizeTimestep": "2e-09",
            "CritPhysDensity": "0",
            "MaxSfrTimescale": "2.27",
            "CritOverDensity": "57.7",
            "TempSupernova": "5.73e+07",
            "TempClouds": "1000",
            "FactorEVP": "573",
            "TemperatureThresh": "0",
            "InitGasTemp": "170",
            "MinGasTemp": "5",
            "MinimumDensityOnStartUp": "1e-20",
            "LimitUBelowThisDensity": "0",
            "LimitUBelowCertainDensityToThisValue": "0",
            "MinEgySpec": "0",
            "TypeOfOpeningCriterion": "1",
            "ErrTolTheta": "0.7",
            "ErrTolForceAcc": "0.0025",
            "MultipleDomains": "8",
            "TopNodeFactor": "2.5",
            "ActivePartFracForNewDomainDecomp": "0.01",
            "DesNumNgb": "64",
            "MaxNumNgbDeviation": "4",
            "UnitLength_in_cm": "3.08568e+21",
            "UnitMass_in_g": "1.989e+43",
            "UnitVelocity_in_cm_per_s": "100000",
            "GravityConstantInternal": "0",
            "SofteningTypeOfPartType0": "0",
            "SofteningTypeOfPartType1": "1",
            "SofteningTypeOfPartType2": "1",
            "SofteningTypeOfPartType3": "1",
            "SofteningTypeOfPartType4": "1",
            "SofteningTypeOfPartType5": "2",
            "GasSoftFactor": "2.5",
            "MinimumComovingHydroSoftening": "0.25",
            "AdaptiveHydroSofteningSpacing": "1.2",
            "CellShapingSpeed": "0.5",
            "CellMaxAngleFactor": "2.25",
            "ReferenceGasPartMass": "0",
            "TargetGasMassFactor": "1",
            "RefinementCriterion": "1",
            "DerefinementCriterion": "1",
            "MHDSeedDir": "4",
            "MHDSeedValue": "1e-14",
            "ErrTolThetaSubfind": "0.7",
            "DesLinkNgb": "20",
            "IMF_MinMass_Msun": "0.1",
            "IMF_MaxMass_Msun": "100",
            "AGB_MassTransferOn": "1",
            "SNIa_MassTransferOn": "1",
            "SNII_MassTransferOn": "1",
            "SNII_MinMass_Msun": "8",
            "SNII_MaxMass_Msun": "100",
            "SNIa_Rate_TAU": "0.04",
            "SNIa_Rate_Norm": "0.0013",
            "DesNumNgbEnrichment": "64",
            "MaxNumNgbDeviationEnrichment": "4",
            "NSNS_MassTransferOn": "1",
            "NSNS_MassPerEvent": "0.05",
            "NSNS_Rate_TAU": "0.1",
            "NSNS_per_SNIa": "0.001",
            "ThermalWindFraction": "0.1",
            "VariableWindSpecMomentum": "0",
            "WindFreeTravelMaxTimeFactor": "0.025",
            "WindFreeTravelDensFac": "0.05",
            "TimeBetOnTheFlyFoF": "1.03",
            "MinWindVel": "350",
            "WindEnergyReductionFactor": "0.25",
            "WindEnergyReductionMetallicity": "0.002",
            "WindEnergyReductionExponent": "2",
            "BlackHoleAccretionFactor": "1",
            "BlackHoleFeedbackFactor": "0.1",
            "BlackHoleEddingtonFactor": "1",
            "SeedBlackHoleMass": "8e-05",
            "MinFoFMassForNewSeed": "5",
            "DesNumNgbBlackHole": "128",
            "BlackHoleMaxAccretionRadius": "1e+20",
            "BlackHoleRadiativeEfficiency": "0.2",
            "QuasarThreshold": "0.002",
            "RadioFeedbackMinDensityFactor": "0.01",
            "BlackHoleCenteringMassMultiplier": "1000",
            "MinMetalTemp": "10000",
            "SelfShieldingDensity": "0.1295",
            "ObscurationFactor": "0.3",
            "ObscurationSlope": "0.07",
            "FactorForSofterEQS": "0.3",
            "TempForSofterEQS": "10000",
            "WindDumpFactor": "0.6",
        }
        arepo_parameters.update(config.parameter_overrides)

        def subfind_prep(
            num: int,
            snapshot: Path,
            arepo_params: dict[str, str],
            config: SubfindConfig = config,
        ) -> se.Task:
            config.output_dir.mkdir(exist_ok=True, parents=True)
            with open(config.output_dir / "arepo_subfind_param.txt", "w") as f:
                max_length = max(len(k) for k in arepo_params)
                f.writelines(f"{k:{max_length}} {v}\n" for k, v in arepo_params.items())

            Path.symlink_to(
                config.output_dir / f"snap_{num:03d}.hdf5",
                os.path.relpath(snapshot.resolve(), config.output_dir.resolve()),
            )
            return se.Task(
                [
                    config.arepo_prefix / "Arepo",
                    "./arepo_subfind_param.txt",
                    "3",
                    num,
                ],
                1,
                config.num_tasks,
                modules=config.modules,
            )

        tasks: list[se.Task] = [
            se.TaskGenerator(
                partial(
                    subfind_prep,
                    snap,
                    config.parent.snaps_gadget[snap],
                    arepo_parameters,
                ),
                cwd=sim_dir,
            )
            for snap in config.snap_nums or config.parent.snap_nums
        ]

        def mv_groups(config: SubfindConfig = config):
            for snap in config.snap_nums or config.parent.snap_nums:
                Path.rename(
                    config.output_dir / f"fof_subhalo_tab_{snap:03d}.hdf5",
                    config.output_dir / f"groups_{snap:03d}.hdf5",
                )

        mv_task = se.PyTask(mv_groups, priority=1, dependencies=tasks)
        return [*tasks, mv_task]


def _mk_sublink(config: SublinkConfig, sim_dir: Path) -> list[se.Task]:
    def sublink_pre(kind: Literal["Sub", "Gal"], config: SublinkConfig = config):
        if kind == "Sub":
            dir = config.output_dir
        elif kind == "Gal":
            dir = config.gal_output_dir
        dir.mkdir(exist_ok=True, parents=True)
        (dir / "subfind").mkdir(exist_ok=True, parents=True)

        for n, i in enumerate(config.parent.snap_nums):
            Path.symlink_to(
                Path(f"{dir}/subfind/fof_subhalo_tab_{n:03d}.hdf5"),
                f"{config.subfind.output_dir}/groups_{i:03d}.hdf5",
            )
            Path.symlink_to(
                Path(f"{dir}/subfind/snap_{n:03d}.hdf5"),
                f"{config.subfind.output_dir}/snap-groupordered-storeids_{i:03d}.hdf5",
            )

    def cleanup(kind: Literal["Sub", "Gal"], config: SublinkConfig = config):
        if kind == "Sub":
            dir = config.output_dir
        elif kind == "Gal":
            dir = config.gal_output_dir
        to_delete = [
            *dir.glob("sublink_*.hdf5"),
            dir / "columns",
            *dir.glob("tree.*.hdf5"),
            *dir.glob("tree_extended.*.hdf5"),
            dir / "subfind",
        ]
        for f in to_delete:
            if f.is_dir():
                shutil.rmtree(f)
            else:
                f.unlink()

    def tasks(
        kind: Literal["Sub", "Gal"],
        config: SublinkConfig = config,
        sim_dir: Path = sim_dir,
    ):
        if kind == "Sub":
            dir = config.output_dir
        elif kind == "Gal":
            dir = config.gal_output_dir
        return se.series(
            [
                se.PyTask(partial(sublink_pre, kind), cwd=sim_dir),
                se.Task(
                    [
                        config.sublink_prefix / "Descendants" / "find_descendants",
                        dir / "subfind",
                        dir / "sublink_first",
                        0,
                        len(config.parent.snap_nums) - 1,
                        0,
                        len(config.parent.snap_nums) - 1,
                        "Subhalos" if kind == "Sub" else "Galaxies",
                        "first",
                        "/dev/null",
                    ],
                    1,
                    1,
                    modules=config.modules,
                    cwd=sim_dir,
                ),
                se.Task(
                    [
                        config.sublink_prefix / "Descendants" / "find_descendants",
                        dir / "subfind",
                        dir / "sublink_second",
                        0,
                        len(config.parent.snap_nums) - 1,
                        0,
                        len(config.parent.snap_nums) - 1,
                        "Subhalos" if kind == "Sub" else "Galaxies",
                        "second",
                        "/dev/null",
                    ],
                    1,
                    1,
                    modules=config.modules,
                    cwd=sim_dir,
                ),
                se.Task(
                    [
                        config.sublink_prefix / "Descendants" / "compare_descendants",
                        dir / "sublink",
                        0,
                        len(config.parent.snap_nums) - 1,
                        "/dev/null",
                    ],
                    1,
                    1,
                    modules=config.modules,
                    cwd=sim_dir,
                ),
                se.Task(
                    [
                        config.sublink_prefix / "SubhaloTrees" / "build_trees",
                        dir / "sublink",
                        dir / "tree",
                        0,
                        len(config.parent.snap_nums) - 1,
                        "/dev/null",
                    ],
                    1,
                    1,
                    modules=config.modules,
                    cwd=sim_dir,
                ),
                se.Task(
                    [
                        sys.executable,
                        config.sublink_prefix / "Python" / "create_columns.py",
                        dir / "sublink",
                        dir,
                        0,
                        len(config.parent.snap_nums) - 1,
                        1,
                        0,
                    ],
                    1,
                    1,
                    cwd=sim_dir,
                ),
                se.Task(
                    [
                        sys.executable,
                        config.sublink_prefix / "Python" / "create_extended_trees.py",
                        dir / "sublink",
                        dir,
                        len(config.parent.snap_nums) - 1,
                    ],
                    1,
                    1,
                    cwd=sim_dir,
                ),
                se.Task(
                    [
                        sys.executable,
                        config.sublink_prefix / "Python" / "concatenate_trees.py",
                        dir / "tree",
                    ],
                    1,
                    1,
                    cwd=sim_dir,
                ),
                se.Task(
                    [
                        sys.executable,
                        config.sublink_prefix / "Python" / "concatenate_trees.py",
                        dir / "tree_extended",
                    ],
                    1,
                    1,
                    cwd=sim_dir,
                ),
                se.Task(
                    [
                        sys.executable,
                        config.sublink_prefix / "Python" / "compute_offsets.py",
                        dir / "subfind",
                        dir,
                        0,
                        len(config.parent.snap_nums) - 1,
                    ],
                    1,
                    1,
                    cwd=sim_dir,
                ),
            ]
        )

    if config.parent.nbody:
        return tasks("Sub")
    else:
        return [*tasks("Sub"), *tasks("Gal")]


def _mk_rockstar(config: RockstarConfig, sim_dir: Path) -> list[se.Task]:

    def setup(config: RockstarConfig = config):
        cosmology = config.parent.get_cosmology()

        params = {
            "FILE_FORMAT": "GADGET",
            "PARTICLE_MASS": 0,
            "GADGET_LENGTH_CONVERSION": 1e-3,
            "GADGET_MASS_CONVERSION": 1e10,
            "MASS_DEFINITION": "vir",
            "PARALLEL_IO": 1,
            "PERIODIC": 1,
            "FORCE_RES": 0.0015,
            "MIN_HALO_OUTPUT_SIZE": 100,
            "BOX_SIZE": cosmology.boxsize,
            "INBASE": config.output_dir / "snapshot_files",
            "FILENAME": "snap_<snap>.hdf5",
            "NUM_BLOCKS": 1,
            "OUTBASE": config.output_dir.resolve(),
            "NUM_WRITERS": config.num_cpus,
            "FORK_READERS_FROM_WRITERS": 1,
            "FORK_PROCESSORS_PER_MACHINE": config.num_cpus,
        }
        with open(config.output_dir / "rockstar_params.cfg", "w") as f:
            for k, v in params:
                if isinstance(v, Path):
                    v = str(v)
                if isinstance(v, str):
                    v = f'"{v}"'
                if isinstance(v, (float, int)):
                    v = str(v)
                f.write(f"{k} = {v}\n")

        config.output_dir.mkdir(parents=True, exist_ok=True)
        (config.output_dir / "snapshot_files").mkdir(parents=True, exist_ok=True)
        for i, num in enumerate(sorted(config.parent.snaps_gadget)):
            path = config.parent.snaps_gadget[num]
            Path.symlink_to(
                config.output_dir / "snapshot_files" / f"snap_{i:03d}.hdf5",
                path,
            )

        if (auto := config.output_dir / "auto-rockstar.cfg").exists():
            auto.unlink()

    def run_rockstar(config: RockstarConfig = config):
        main_process = subprocess.Popen(
            [
                config.rockstar_prefix / "rockstar-galaxies",
                "-c",
                config.output_dir / "rockstar_params.cfg",
            ]
        )
        while not (config.output_dir / "auto-rockstar.cfg").exists():
            sleep(1)

        subprocess.run(
            [
                config.rockstar_prefix / "rockstar-galaxies",
                "-c",
                config.output_dir / "auto-rockstar.cfg",
            ],
            check=True,
        )
        main_process.wait()

    return se.series(
        [
            se.PyTask(setup, cwd=sim_dir),
            se.PyTask(
                run_rockstar,
                cpus=config.num_cpus,
                cwd=sim_dir,
                modules=config.modules,
            ),
        ]
    )


def _mk_consistent_trees(config: ConsistentTreesConfig, sim_dir: Path) -> se.PyTask:
    def ct(config: ConsistentTreesConfig = config):
        output_dir = config.rockstar.output_dir.resolve()
        perl = lambda *args: subprocess.run(
            ["perl", *args],
            check=True,
        )
        perl(
            config.rockstar.rockstar_prefix / "scripts/gen_merger_cfg.pl",
            output_dir / "rockstar.cfg",
        )
        with contextlib.chdir(config.consistent_trees_prefix):
            while True:
                merger_tree = subprocess.run(
                    [
                        "perl",
                        "./do_merger_tree.pl",
                        config.rockstar.output_dir / "outputs/merger_tree.cfg",
                    ],
                    check=True,
                    capture_output=True,
                    encoding="ascii",
                )
                if "Error: too few halos at scale factor" in merger_tree.stderr:
                    with open(output_dir / "outputs/scales.txt") as f:
                        lines = f.readlines()
                    with open(output_dir / "outputs/scales.txt", "w") as f:
                        f.writelines(lines[1:])
                else:
                    break
            perl("./halo_trees_to_catalog.pl", output_dir / "outputs/merger_tree.cfg")

        to_delete = [
            *output_dir.glob("halos*.ascii"),
            *output_dir.glob("halos*.bin"),
            *output_dir.glob("out_*.list"),
            output_dir / "auto-rockstar.cfg",
            output_dir / "restart.cfg",
            output_dir / "rockstar.cfg",
            output_dir / "outputs",
            output_dir / "profiling",
        ]
        for f in to_delete:
            if f.is_dir():
                shutil.rmtree(f)
            else:
                f.unlink()

    return se.PyTask(ct, modules=config.modules, cwd=sim_dir)


def _mk_cmd2d(config: CMD2DConfig, sim_dir: Path) -> list[se.PyTask]:
    if config.redshifts:
        return [
            se.PyTask(
                partial(run_cmd2, config, redshift=z), cwd=sim_dir, cpus=config.num_cpus
            )
            for z in config.redshifts
        ]
    else:
        return [
            se.PyTask(
                partial(run_cmd2, config, snapshot=n), cwd=sim_dir, cpus=config.num_cpus
            )
            for n in config.snapshots
        ]


def _mk_cmd3d(config: CMD3DConfig, sim_dir: Path) -> list[se.PyTask]:
    if config.redshifts:
        return [
            se.PyTask(
                partial(run_cmd3, config, g, redshift=z),
                cwd=sim_dir,
                cpus=config.num_cpus,
            )
            for z in config.redshifts
            for g in config.grids
        ]
    else:
        return [
            se.PyTask(
                partial(run_cmd3, config, g, snapshot=n),
                cwd=sim_dir,
                cpus=config.num_cpus,
            )
            for n in config.snapshots
            for g in config.grids
        ]


def _mk_pk(config: PkConfig, sim_dir: Path) -> list[se.PyTask]:
    return [
        se.PyTask(full_pk(config, snapshot), cwd=sim_dir, cpus=config.num_cpus)
        for snapshot in config.parent.snaps_gadget.values()
    ]


def _mk_disperse(config: DisperseConfig, sim_dir: Path) -> list[se.Task]:
    last_snapnum = max(config.parent.snaps_gadget.keys())
    last_snap = config.parent.snaps_gadget[last_snapnum]

    with contextlib.chdir(sim_dir):
        cosmology = config.parent.get_cosmology()

    if config.cut >= 1000:
        cut_str = f"{config.cut:%.0e}"
    else:
        cut_str = f"{config.cut:%d}"

    return se.series(
        [
            se.PyTask(
                partial(
                    make_mesh,
                    last_snap,
                    config.grid,
                    config.sigma,
                    config.output_dir,
                    normalized=True,
                ),
                config.num_cpus,
                cwd=sim_dir,
            ),
            se.Task(
                [
                    config.disperse_prefix / "fieldconv",
                    config.output_dir
                    / f"masscubegrid-G-{config.grid}_S-{config.sigma:02d}_{last_snapnum:03d}.fits",
                    "-cosmo",
                    cosmology.om,
                    cosmology.ol,
                    1 - (cosmology.om + cosmology.ol),
                    cosmology.h,
                    -1,
                    "-to",
                    "NDField",
                    "-info",
                    "-outName",
                    f"masscubegrid-G-{config.grid}_S-{config.sigma:02d}_{last_snapnum:03d}",
                    "-outDir",
                    config.output_dir,
                ],
                config.num_cpus,
                1,
                cwd=sim_dir,
                modules=config.modules,
            ),
            se.Task(
                [
                    config.disperse_prefix / "mse",
                    config.output_dir
                    / f"masscubegrid-G-{config.grid}_S-{config.sigma:02d}_{last_snapnum:03d}.ND",
                    "-cut",
                    config.cut,
                    "-upSkl",
                    "-manifolds",
                    "-forceLoops",
                    "-periodicity",
                    "111",
                    "-nthreads",
                    config.num_cpus,
                    "-outName",
                    f"masscubegrid-G-{config.grid}_S-{config.sigma:02d}_{last_snapnum:03d}",
                    "-outDir",
                    config.output_dir,
                ],
                config.num_cpus,
                1,
                cwd=sim_dir,
                modules=config.modules,
            ),
            se.Task(
                [
                    config.disperse_prefix / "skelconv",
                    config.output_dir
                    / f"masscubegrid-G-{config.grid}_S-{config.sigma:02d}_{last_snapnum:03d}_c{cut_str}.up.NDskl",
                    "-cosmo",
                    cosmology.om,
                    cosmology.ol,
                    1 - (cosmology.om + cosmology.ol),
                    cosmology.h,
                    -1,
                    "-breakdown",
                    "-smooth",
                    1,
                    "-to",
                    "segs_ascii",
                    "-outName",
                    f"masscubegrid-G-{config.grid}_S-{config.sigma:02d}_{last_snapnum:03d}_c{cut_str}",
                    "-outDir",
                    config.output_dir,
                ],
                config.num_cpus,
                1,
                cwd=sim_dir,
                modules=config.modules,
            ),
            se.Task(
                [
                    config.disperse_prefix / "skelconv",
                    config.output_dir
                    / f"masscubegrid-G-{config.grid}_S-{config.sigma:02d}_{last_snapnum:03d}_c{cut_str}.up.NDskl",
                    "-cosmo",
                    cosmology.om,
                    cosmology.ol,
                    1 - (cosmology.om + cosmology.ol),
                    cosmology.h,
                    -1,
                    "-breakdown",
                    "-smooth",
                    1,
                    "-to",
                    "crits_ascii",
                    "-outName",
                    f"masscubegrid-G-{config.grid}_S-{config.sigma:02d}_{last_snapnum:03d}_c{cut_str}",
                    "-outDir",
                    config.output_dir,
                ],
                config.num_cpus,
                1,
                cwd=sim_dir,
                modules=config.modules,
            ),
            se.Task(
                [
                    config.disperse_prefix / "skelconv",
                    config.output_dir
                    / f"masscubegrid-G-{config.grid}_S-{config.sigma:02d}_{last_snapnum:03d}_c{cut_str}.up.NDskl",
                    "-cosmo",
                    cosmology.om,
                    cosmology.ol,
                    1 - (cosmology.om + cosmology.ol),
                    cosmology.h,
                    -1,
                    "-breakdown",
                    "-smooth",
                    1,
                    "-to",
                    "NDskl_ascii",
                    "-outName",
                    f"masscubegrid-G-{config.grid}_S-{config.sigma:02d}_{last_snapnum:03d}_c{cut_str}",
                    "-outDir",
                    config.output_dir,
                ],
                config.num_cpus,
                1,
                cwd=sim_dir,
                modules=config.modules,
            ),
            se.PyTask(
                partial(
                    disperse2hdf5,
                    config.output_dir
                    / f"masscubegrid-G-{config.grid}_S-{config.sigma:02d}_{last_snapnum:03d}_c{cut_str}.BRK.S001.a.NDskl",
                    config.subfind.output_dir / f"groups_{last_snapnum:03d}.hdf5",
                    True,
                    config.output_dir,
                    cosmology.boxsize,
                    config.grid,
                )
            ),
        ]
    )
