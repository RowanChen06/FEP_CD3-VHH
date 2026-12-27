"""按需用单点能量和力比较同坐标的物理投影与独立参考，默认关闭。
需要相应的 Python 接口。两种引擎均只计算单点，不做积分或窗口采样。
"""

from fep_common import require

from .assembly import combine, slice_structure


def openmm_values(parm, cutoff, np):
    import openmm as mm
    from openmm import app, unit

    system = parm.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=cutoff * unit.angstrom,
        constraints=None,
        rigidWater=False,
        removeCMMotion=False,
        ewaldErrorTolerance=1e-5,
    )
    groups = {}
    for force in system.getForces():
        name = type(force).__name__
        force.setForceGroup(groups.setdefault(name, len(groups)))
    integrator = mm.VerletIntegrator(0.001 * unit.picoseconds)
    platform = mm.Platform.getPlatformByName("CPU")
    context = mm.Context(system, integrator, platform, {"Threads": "1", "DeterministicForces": "true"})
    try:
        context.setPositions(np.asarray(parm.coordinates) * unit.angstrom)
        state = context.getState(getEnergy=True, getForces=True)
        energy = {
            name: context.getState(getEnergy=True, groups={group})
            .getPotentialEnergy()
            .value_in_unit(unit.kilocalories_per_mole)
            for name, group in groups.items()
        }
        energy["total"] = state.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
        forces = state.getForces(asNumpy=True).value_in_unit(unit.kilocalories_per_mole / unit.angstrom)
        return energy, np.array(forces)
    finally:
        del context, integrator


def sander_values(parm, cutoff, work, label, np):
    import sander

    path = work / f"{label}.prmtop"
    parm.write_parm(str(path))
    options = sander.pme_input()
    options.cut = cutoff
    if hasattr(options, "ntc"):
        options.ntc = 1
    if hasattr(options, "ntf"):
        options.ntf = 1
    with sander.setup(str(path), np.asarray(parm.coordinates), np.asarray(parm.box), options):
        energy, forces = sander.energy_forces()
    terms = {
        key: float(getattr(energy, key))
        for key in ("tot", "bond", "angle", "dihedral", "vdw", "elec", "vdw_14", "elec_14")
        if hasattr(energy, key)
    }
    require("tot" in terms, "sander 单点没有总势能结果")
    return terms, np.asarray(forces, dtype=float).reshape(-1, 3)


def compare_single_point(hybrid, reference, active, engine, cutoff, namespace, log, np):
    if engine == "off":
        return None
    indices = sorted(active)
    # Slice into the active atom order and keep the original periodic cell.
    projection = combine([slice_structure(hybrid, indices, hybrid.coordinates[indices])], hybrid.box)
    reference_order = np.array([active[index] for index in indices])
    if engine == "sander":
        h_energy, h_force = sander_values(projection, cutoff, namespace, "projected", np)
        r_energy, r_force = sander_values(reference, cutoff, namespace, "reference", np)
    else:
        h_energy, h_force = openmm_values(projection, cutoff, np)
        r_energy, r_force = openmm_values(reference, cutoff, np)
    require(set(h_energy) == set(r_energy), "单点输出的分项能量不一致")
    require(
        np.isfinite(h_force).all()
        and np.isfinite(r_force).all()
        and all(np.isfinite(v) for v in (*h_energy.values(), *r_energy.values())),
        "单点能量或力含非有限数值",
    )
    errors = {key: h_energy[key] - r_energy[key] for key in h_energy}
    delta_force = h_force - r_force[reference_order]
    force_norm = np.linalg.norm(delta_force, axis=1)
    max_error = max(abs(value) for value in errors.values())
    worst_force = float(np.max(force_norm))
    rms = float(np.sqrt(np.mean(force_norm * force_norm)))
    with log.open("w", encoding="utf-8") as handle:
        print(
            f"Engine {engine}. Physical projection and reference at identical coordinates.", file=handle
        )
        print("component,projection_kcal_mol,reference_kcal_mol,delta_kcal_mol", file=handle)
        for key in sorted(errors):
            print(f"{key},{h_energy[key]:.9f},{r_energy[key]:.9f},{errors[key]:.9f}", file=handle)
        print(f"Maximum per-atom force norm difference {worst_force:.9f} kcal/mol/Å", file=handle)
        print(f"RMS per-atom force norm difference {rms:.9f} kcal/mol/Å", file=handle)
    return max_error, worst_force, rms
