import math
from pathlib import Path

import h5py
import hdf5plugin as _  # noqa
import numpy as np
import pygadgetreader


def swift2gadget(src: Path, dst: Path):
    output_units = {
        "UnitLength_in_cm": 3.085678e21,
        "UnitMass_in_g": 1.989e43,
        "UnitVelocity_in_cm_per_s": 100000.0,
        "Msun_in_g": 1.989e33,
        "Year_in_s": 31557600,
    }

    output_units["UnitTime_in_s"] = (
        output_units["UnitLength_in_cm"] / output_units["UnitVelocity_in_cm_per_s"]
    )

    attrs_update = [
        "CanHaveTypes",
        "Flag_Entropy_ICs",
        "InitialMassTable",
        "MassTable",
        "NumPart_ThisFile",
        "NumPart_Total",
        "NumPart_Total_HighWord",
        "TotalNumberOfParticles",
    ]

    with h5py.File(dst, "a") as hf_out, h5py.File(src, "r") as hf_in:
        hf_out.create_group("Header")
        scale_factor: float = hf_in["Cosmology"].attrs["Scale-factor"][0]
        hubble_param: float = hf_in["Cosmology"].attrs["H0 [internal units]"][0] / 100

        fields: list[tuple[str, str, float | None, bool]] = [
            ("PartType0/ParticleIDs", "PartType0/ParticleIDs", None, False),
            (
                "PartType0/Coordinates",
                "PartType0/Coordinates",
                output_units["UnitLength_in_cm"] * scale_factor / hubble_param,
                False,
            ),
            (
                "PartType0/StarFormationRates",
                "PartType0/StarFormationRate",
                output_units["Msun_in_g"] / output_units["Year_in_s"],
                True,
            ),
            (
                "PartType0/Masses",
                "PartType0/Masses",
                output_units["UnitMass_in_g"] / hubble_param,
                False,
            ),
            (
                "PartType0/InternalEnergies",
                "PartType0/InternalEnergy",
                output_units["UnitVelocity_in_cm_per_s"] ** 2,
                False,
            ),
            (
                "PartType0/Densities",
                "PartType0/Density",
                output_units["UnitMass_in_g"]
                * output_units["UnitLength_in_cm"] ** -3
                * scale_factor**-3
                * hubble_param**2,
                False,
            ),
            (
                "PartType0/Velocities",
                "PartType0/Velocities",
                output_units["UnitVelocity_in_cm_per_s"] * scale_factor**0.5,
                False,
            ),
            (
                "PartType0/SmoothingLengths",
                "PartType0/SmoothingLength",
                output_units["UnitLength_in_cm"] * scale_factor / hubble_param,
                False,
            ),
            ("PartType0/Temperatures", "PartType0/Temperatures", 1, False),
            # Electron Number Densities are broken
            # ("PartType0/ElectronNumberDensities", "PartType0/ElectronAbundance", 1, False),
            ("PartType1/ParticleIDs", "PartType1/ParticleIDs", None, False),
            (
                "PartType1/Coordinates",
                "PartType1/Coordinates",
                output_units["UnitLength_in_cm"] * scale_factor / hubble_param,
                False,
            ),
            (
                "PartType1/Masses",
                "PartType1/Masses",
                output_units["UnitMass_in_g"] / hubble_param,
                False,
            ),
            (
                "PartType1/Velocities",
                "PartType1/Velocities",
                output_units["UnitVelocity_in_cm_per_s"] * scale_factor**0.5,
                False,
            ),
            ("PartType4/ParticleIDs", "PartType4/ParticleIDs", None, False),
            (
                "PartType4/Coordinates",
                "PartType4/Coordinates",
                output_units["UnitLength_in_cm"] * scale_factor / hubble_param,
                False,
            ),
            (
                "PartType4/Masses",
                "PartType4/Masses",
                output_units["UnitMass_in_g"] / hubble_param,
                False,
            ),
            (
                "PartType4/Velocities",
                "PartType4/Velocities",
                output_units["UnitVelocity_in_cm_per_s"] * scale_factor**0.5,
                False,
            ),
            (
                "PartType4/SmoothingLengths",
                "PartType4/SmoothingLength",
                output_units["UnitLength_in_cm"] * scale_factor / hubble_param,
                False,
            ),
            (
                "PartType4/InitialMasses",
                "PartType4/InitialMass",
                output_units["UnitMass_in_g"] / hubble_param,
                False,
            ),
            (
                "PartType4/BirthScaleFactors",
                "PartType4/StellarFormationTime",
                None,
                False,
            ),
            ("PartType5/ParticleIDs", "PartType5/ParticleIDs", None, False),
            (
                "PartType5/Coordinates",
                "PartType5/Coordinates",
                output_units["UnitLength_in_cm"] * scale_factor / hubble_param,
                False,
            ),
            (
                "PartType5/DynamicalMasses",
                "PartType5/Masses",
                output_units["UnitMass_in_g"] / hubble_param,
                False,
            ),
            (
                "PartType5/SubgridMasses",
                "PartType5/BH_Mass",
                output_units["UnitMass_in_g"] / hubble_param,
                False,
            ),
            (
                "PartType5/Velocities",
                "PartType5/Velocities",
                output_units["UnitVelocity_in_cm_per_s"] * scale_factor**0.5,
                False,
            ),
            (
                "PartType5/SmoothingLengths",
                "PartType5/SmoothingLength",
                output_units["UnitLength_in_cm"] * scale_factor / hubble_param,
                False,
            ),
            (
                "PartType5/AccretionRates",
                "PartType5/Mdot",
                output_units["UnitMass_in_g"] / output_units["UnitTime_in_s"],
                False,
            ),
        ]

        ## set up input units
        # input_units = {
        #     'UnitLength_in_cm': 3.08568e+24,
        #     'UnitMass_in_g': 1.98841e+43,
        #     'UnitTime_in_s': 3.08568e+19,

        # }
        # input_units['UnitVelocity_in_cm_per_s'] = input_units['UnitLength_in_cm'] /\
        #         input_units['UnitTime_in_s']

        hf_out["Header"].attrs.update(hf_in["Header"].attrs)

        # ## add cosmo information
        hf_out["Header"].attrs["Omega0"] = (
            hf_in["Cosmology"].attrs["Omega_b"][0]
            + hf_in["Cosmology"].attrs["Omega_cdm"][0]
        )
        hf_out["Header"].attrs["OmegaLambda"] = hf_in["Cosmology"].attrs[
            "Omega_lambda"
        ][0]
        hf_out["Header"].attrs["HubbleParam"] = hf_in["Cosmology"].attrs["h"][0]

        ## add extra flags
        hf_out["Header"].attrs["Flag_Cooling"] = 0
        hf_out["Header"].attrs["Flag_DoublePrecision"] = 0
        hf_out["Header"].attrs["Flag_Feedback"] = 0
        hf_out["Header"].attrs["Flag_IC_Info"] = 0
        hf_out["Header"].attrs["Flag_Metals"] = 11
        hf_out["Header"].attrs["Flag_Sfr"] = 0
        hf_out["Header"].attrs["Flag_StellarAge"] = 0

        ## fix boxsize dimensions (3 -> 1)
        hf_out["Header"].attrs["BoxSize"] = (
            hf_out["Header"].attrs["BoxSize"][0] * hubble_param * 1000
        )

        hf_out["Header"].attrs["Redshift"] = hf_out["Header"].attrs["Redshift"][0]
        hf_out["Header"].attrs["Time"] = hf_out["Header"].attrs["Scale-factor"][0]

        hf_out["Header"].attrs["ExpansionFactor"] = 1.0 / (
            1.0 + hf_out["Header"].attrs["Redshift"]
        )

        # Omega_0 = hf_out['Header'].attrs['Omega0']
        # redshift = hf_out['Header'].attrs['Redshift']
        # Omega_l = hf_out['Header'].attrs['OmegaLambda']
        # hf_out['Header'].attrs['H(z)'] = 100.0*np.sqrt(Omega_0*(1.0+redshift)**3+Omega_l)

        ## Remove extra PartType (7 -> 6) from header info
        hf_out["Header"].attrs["NumPartTypes"] = 6

        for attr in attrs_update:
            hf_out["Header"].attrs[attr] = hf_out["Header"].attrs[attr][:-1]

        ## Time means time since big bang in SWIFT, but scale_factor in GADGET
        hf_out["Header"].attrs["Time"] = scale_factor

        for field in fields:
            in_name, out_name, out_unit, remove_negative = field

            if in_name not in hf_in:
                continue

            temp = hf_in[in_name][:]

            ## get SWIFT conversions to CGS
            conv_factor = hf_in[in_name].attrs[
                (
                    "Conversion factor to physical CGS "
                    "(including cosmological corrections)"
                )
            ]

            # remove negative values (applicable for SFRs)
            if remove_negative:
                temp[temp < 0] = 0.0

            if (conv_factor != 1.0) and (out_unit is not None):
                conv_factor /= out_unit
                temp *= conv_factor
            hf_out.create_dataset(
                out_name,
                temp.shape,
                dtype=temp.dtype,
                compression="gzip",
                shuffle=True,
                data=temp,
            )

        # Do metallicities separately
        in_fields = [
            "PartType0/ElementMassFractions",
            "PartType4/ElementMassFractions",
        ]
        out_fields = [
            "PartType0/Metallicity",
            "PartType4/Metallicity",
        ]

        for in_field, out_field in zip(in_fields, out_fields):
            if in_name not in hf_in:
                continue

            temp = hf_in[in_field][:]

            out = np.zeros((len(temp), 11), dtype=temp.dtype)

            out[:, 0] = np.sum(
                temp[:, 2:], axis=1
            )  # Total metallicity, everything past helium
            out[:, 1] = temp[:, 1]  # helium
            out[:, 2] = temp[:, 2]  # carbon
            out[:, 3] = temp[:, 3]  # nitrogen
            out[:, 4] = temp[:, 4]  # oxygen
            out[:, 5] = temp[:, 5]  # neon
            out[:, 6] = temp[:, 6]  # magnesium
            out[:, 7] = temp[:, 7]  # silicon
            out[:, 8] = 0  # sulfur
            out[:, 9] = 0  # calcium
            out[:, 10] = temp[:, 8]  # iron

            hf_out.create_dataset(
                out_field,
                out.shape,
                dtype=out.dtype,
                compression="gzip",
                shuffle=True,
                data=out,
            )

        if "PartType0/SpeciesFractions" in hf_in:
            hf_out.create_dataset(
                "PartType0/NeutralHydrogenAbundance",
                hf_in["PartType0/SpeciesFractions"].shape[0],
                dtype=hf_in["PartType0/SpeciesFractions"].dtype,
                compression="gzip",
                shuffle=True,
                data=hf_in["PartType0/SpeciesFractions"][:, 0],
            )

        if "PartType0/ElectronNumberDensities" in hf_in:
            # Electron number densities are broken in swimba. Just fill it with zeros for now.
            hf_out.create_dataset(
                "PartType0/ElectronAbundance",
                hf_in["PartType0/ElectronNumberDensities"].shape,
                dtype=np.float64,
                compression="gzip",
                shuffle=True,
                data=np.zeros(hf_in["PartType0/ElectronNumberDensities"].shape),
            )


def gadget2hdf5(src: Path, dst: Path):
    with h5py.File(dst, "w") as f:
        header = {}
        original_header = pygadgetreader.readheader(src, "header")
        h = original_header["h"]
        a = original_header["time"]
        header["BoxSize"] = original_header["boxsize"]
        header["Dimension"] = 3
        header["Flag_Entropy_ICs"] = 0
        header["MassTable"] = [0.0] * 7
        header["NumFilesPerSnapshot"] = 1
        header["NumPart_ThisFile"] = [
            original_header["ngas"],
            original_header["ndm"],
        ] + [0] * 5
        header["NumPart_Total"] = [
            original_header["ngas"] & 0xFFFFFFFF,
            original_header["ndm"] & 0xFFFFFFFF,
        ] + [0] * 5
        header["NumPart_Total_HighWord"] = [
            original_header["ngas"] >> 32,
            original_header["ndm"] >> 32,
        ] + [0] * 5
        header["Redshift"] = original_header["redshift"]
        header["Time"] = original_header["time"]

        f_header = f.create_group("Header")
        f_header.attrs.update(header)

        fields = []
        if original_header["ndm"] > 0:
            fields += [
                ("pos", "dm", "PartType1/Coordinates"),
                ("vel", "dm", "PartType1/Velocities"),
                ("pid", "dm", "PartType1/ParticleIDs"),
                # Masses are handled specially because of masstable
                # ("mass", "dm", "PartType1/Masses"),
            ]
        if original_header["ngas"] > 0:
            fields += [
                ("pos", "gas", "PartType0/Coordinates"),
                ("vel", "gas", "PartType0/Velocities"),
                ("mass", "gas", "PartType0/Masses"),
                ("pid", "gas", "PartType0/ParticleIDs"),
            ]

        hdf5_kwargs = {
            "chunks": True,
            "compression": "gzip",
            "fletcher32": True,
            "shuffle": True,
        }

        for gadget_name, gadget_type, hdf5_name in fields:
            data = pygadgetreader.readsnap(src, gadget_name, gadget_type)
            f.create_dataset(hdf5_name, data=data, **hdf5_kwargs)

        if original_header["ndm"] > 0:
            # Special case of DM masses
            try:
                dm_mass = pygadgetreader.readsnap(src, "mass", "dm")
            except KeyError:
                # masses don't exist. Use value from mass_table
                dm_mass = np.full(
                    original_header["ndm"], original_header["massTable"][1]
                )
            f.create_dataset("PartType1/Masses", data=dm_mass, **hdf5_kwargs)

        if original_header["ngas"] > 0:
            # Set smoothing lengths to mean inter-particle separation
            hsm = header["BoxSize"] / np.cbrt(original_header["ngas"])
            f.create_dataset(
                "PartType0/SmoothingLength",
                data=hsm * np.ones(original_header["ngas"]),
                **hdf5_kwargs,
            )

            # Write internal energies
            # based on code from monofonic
            gamma = 5 / 3
            YHe = 0.2457519853817943
            M_gas = f["PartType0/Masses"][:].sum()
            M_dm = f["PartType1/Masses"][:].sum()
            Omega_b = M_gas / (M_gas + M_dm) * original_header["O0"]
            Tcmb0 = 2.7255

            npol = 1 / (gamma - 1) if math.fabs(1.0 - gamma) > 1e-7 else 1
            unitv = 1e5
            adec = 1.0 / (160.0 * (Omega_b * h * h / 0.022) ** (2.0 / 5.0))
            Tini = Tcmb0 / a if a < adec else Tcmb0 / a / a * adec
            mu = (
                4.0 / (8.0 - 5.0 * YHe)
                if Tini > 1e4
                else 4.0 / (1.0 + 3.0 * (1.0 - YHe))
            )
            energy = 1.3806e-16 / 1.6726e-24 * Tini * npol / mu / unitv / unitv
            energies = np.full(original_header["ngas"], energy)
            f.create_dataset("PartType0/InternalEnergy", data=energies, **hdf5_kwargs)

        # Make sure all particles are in the box.
        # Sometimes the conversion results in particles just barely outside the box.
        if original_header["ngas"] > 0:
            f["PartType0/Coordinates"][:] %= header["BoxSize"]
        if original_header["ndm"] > 0:
            f["PartType1/Coordinates"][:] %= header["BoxSize"]


