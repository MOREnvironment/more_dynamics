"""The ``rigid_body`` slot, cut from the rigid-body block (``M_RB``, ``C_RB``,
``mass``, ``center_of_gravity``, ``inertia``; added mass is its own slot).

References
----------
[Fossen 2011] Fossen, T. I. (2011). Handbook of Marine Craft Hydrodynamics
    and Motion Control. Wiley. Through ``more_dynamics.models.rigid_body``,
    which cites it line by line.
[MSS] Fossen, T. I. MSS, MIT, @ cc07579: LIBRARY/modeling/spheroid.m 35-42
    (homogeneous spheroid); CRAFT/USV/models/otter.m 94-98, 122-128 (hull
    with a point payload).

Author:    Enio Krizman
Date:      2026-10-08
"""

import math

import casadi as ca

from more_transformations.casadi import rotations as rotations_casadi
from more_transformations.casadi.parameters import Parameter

from more_dynamics.models.rigid_body.kinetics import rigid_body_casadi, rigid_body_coriolis_casadi
from more_dynamics.models.rigid_body.mass_properties import rigid_body_parameters

from more_dynamics.models.shared.wiring import function_from, restrict, with_passthrough

RIGID_BODY_OUTPUTS = ["M_RB", "C_RB", "mass", "center_of_gravity", "inertia"]

# Declared (own) names, by hand against each part's actual ``name_in()``
# after ``restrict``: ``semi_major_axis``/``semi_minor_axis`` (hull_form) and
# ``water_density`` (site) also remain as inputs but are vehicle couplings,
# resolved by name at the composite plugin, never frozen here.
_HOMOGENEOUS_SPHEROID_OWN = ("body_density", "body_center_of_gravity")
_HULL_WITH_POINT_PAYLOAD_OWN = ("hull_mass", "payload_mass", "hull_center_of_gravity",
                               "payload_position", "radii_of_gyration")


SPHEROID_BODY_MASS_PARAMETERS = (
    Parameter("body_mass", (1, 1), "kg", "body mass m of the vehicle", 0.0, minimum_exclusive=True),
)


def spheroid_body_density():
    """``(body_mass, semi_major_axis, semi_minor_axis) -> body_density``: the mean density of the homogeneous
    spheroid that has the given mass, ``rho_b = m / (4/3 pi a b^2)`` (the volume of a prolate spheroid, MSS
    ``spheroid.m`` 36, ``m = rho_b 4/3 pi a b^2`` solved for ``rho_b``; the mass of ``remus100.m`` 3 is a given)."""
    body_mass = ca.SX.sym("body_mass")
    semi_major_axis = ca.SX.sym("semi_major_axis")
    semi_minor_axis = ca.SX.sym("semi_minor_axis")
    volume = 4.0 / 3.0 * math.pi * semi_major_axis * semi_minor_axis**2  # (spheroid.m 36)
    return function_from("spheroid_body_density", {
        "body_mass": body_mass, "semi_major_axis": semi_major_axis, "semi_minor_axis": semi_minor_axis},
        {"body_density": body_mass / volume})


def homogeneous_spheroid():
    """Mass and inertia from a homogeneous prolate spheroid (spheroid.m
    35-42)."""
    return restrict(rigid_body_casadi(mass_properties="spheroid", coriolis="co"), RIGID_BODY_OUTPUTS,
                    "homogeneous_spheroid")


def homogeneous_spheroid_parameters(*, density_given=True):
    """The part's own declared parameters (``_HOMOGENEOUS_SPHEROID_OWN``); its
    remaining inputs are vehicle couplings, not plugin parameters. With
    ``density_given=False`` ``body_density`` is not declared: the vehicle
    computes it (``spheroid_body_density``) and the part reads it by name."""
    by_name = {d.name: d for d in rigid_body_parameters("spheroid")}
    names = _HOMOGENEOUS_SPHEROID_OWN if density_given else tuple(n for n in _HOMOGENEOUS_SPHEROID_OWN if n != "body_density")
    return tuple(by_name[n] for n in names)


FULL_TENSOR_RIGID_BODY_PARAMETERS = (
    Parameter("body_mass", (1, 1), "kg", "body mass m", 0.0, minimum_exclusive=True),
    Parameter("inertia_diagonal", (3, 1), "kg*m^2", "[Ix, Iy, Iz] about the CO", 0.0, minimum_exclusive=True),
    Parameter("inertia_products", (3, 1), "kg*m^2",
             "[Ixy, Iyz, Ixz] about the CO; I = [[Ix,-Ixy,-Ixz],[-Ixy,Iy,-Iyz],[-Ixz,-Iyz,Iz]] (npsauv.m 159-161)"),
    Parameter("body_center_of_gravity", (3, 1), "m", "CO -> CG r_g, body axes (FRD)"),
)


def full_tensor_rigid_body():
    """``M_RB`` only, of a body whose full inertia tensor about the CO is
    given directly (not a diagonal spheroid or hull_with_payload form):
    ``M_RB = [[m I3, -m S(r_g)], [m S(r_g), I_o]]`` (Fossen 2011, eq. 3.44,
    p. 52, the general-origin form; MSS ``npsauv.m`` 159-164).

    No ``C_RB``: a full-tensor-inertia vehicle's own hydrodynamic-force
    equations (e.g. ``npsauv.m`` 241-274) can embed the rigid-body
    Coriolis-centripetal terms directly, evaluated with the relative
    velocity and no separate ``-C nu_r`` term in the equation of motion
    (unlike a spheroid-inertia vehicle, e.g. ``remus100.m`` 257-258) —
    ``coefficient_loads`` reproduces them there, bug-for-bug with MSS (a
    candidate MSS sign inconsistency in the pitch moment is flagged there,
    not fixed: rule 15)."""
    body_mass = ca.SX.sym("body_mass")
    inertia_diagonal = ca.SX.sym("inertia_diagonal", 3)
    inertia_products = ca.SX.sym("inertia_products", 3)  # [Ixy, Iyz, Ixz]
    r_g = ca.SX.sym("body_center_of_gravity", 3)
    Ixy, Iyz, Ixz = inertia_products[0], inertia_products[1], inertia_products[2]
    inertia = ca.vertcat(  # I_o, about the CO (npsauv.m 159-161)
        ca.horzcat(inertia_diagonal[0], -Ixy, -Ixz),
        ca.horzcat(-Ixy, inertia_diagonal[1], -Iyz),
        ca.horzcat(-Ixz, -Iyz, inertia_diagonal[2]))
    s_r = rotations_casadi.skew(r_g)
    m_rb = ca.vertcat(  # (Fossen 2011, eq. 3.44, p. 52; npsauv.m 163-164)
        ca.horzcat(body_mass * ca.SX.eye(3), -body_mass * s_r),
        ca.horzcat(body_mass * s_r, inertia))
    return function_from(
        "full_tensor_rigid_body",
        {"body_mass": body_mass, "inertia_diagonal": inertia_diagonal, "inertia_products": inertia_products,
         "body_center_of_gravity": r_g},
        {"M_RB": m_rb, "mass": body_mass, "center_of_gravity": r_g,
         "inertia_diagonal": inertia_diagonal, "inertia_products": inertia_products})


def full_tensor_rigid_body_coriolis(coriolis="co"):
    """``(nu, mass, center_of_gravity, inertia_diagonal, inertia_products) -> C_RB`` of a body whose full inertia tensor
    about the CO is given, the quantities ``full_tensor_rigid_body`` hands on by name. The tensor about the CG is
    ``I_g = I_o + m S(r_g)^2`` (the parallel-axis theorem solved for ``I_g``, Fossen 2011, eq. 3.34, p. 50, with
    ``I_o = I_g - m S(r_g)^2``) and ``C_RB = H^T diag(m S(w), -S(I_g w)) H`` (Fossen 2011, eqs. 3.21, p. 49, and 3.27,
    p. 50), ``w = nu[3:6]``, the form of the homogeneous spheroid, so a given tensor equal to a spheroid's own gives the
    same matrix. ``coriolis="book"`` is the parametrisation by the angular velocity alone of Fossen 2011, eqs. 3.29,
    p. 50, and 3.57, p. 55 (``[[m S(w), -m S(w) S(r_g)], [m S(r_g) S(w), -S(I_o w)]]``), the one for which ``M_RB
    nu_c_dot + C_RB(nu) nu_c = 0`` in an irrotational current. Frame BODY, about the CO."""
    if coriolis not in ("co", "book"):
        raise ValueError(f"coriolis must be 'co' or 'book', got {coriolis!r}")
    nu = ca.SX.sym("nu", 6)
    body_mass = ca.SX.sym("mass")
    r_g = ca.SX.sym("center_of_gravity", 3)
    inertia_diagonal = ca.SX.sym("inertia_diagonal", 3)
    inertia_products = ca.SX.sym("inertia_products", 3)  # [Ixy, Iyz, Ixz]
    Ixy, Iyz, Ixz = inertia_products[0], inertia_products[1], inertia_products[2]
    inertia_o = ca.vertcat(
        ca.horzcat(inertia_diagonal[0], -Ixy, -Ixz),
        ca.horzcat(-Ixy, inertia_diagonal[1], -Iyz),
        ca.horzcat(-Ixz, -Iyz, inertia_diagonal[2]))
    s_r = rotations_casadi.skew(r_g)
    inertia_g = inertia_o + body_mass * s_r @ s_r  # I_g = I_o + m S(r_g)^2 (Fossen 2011, eq. 3.34, p. 50)
    return function_from("full_tensor_rigid_body_coriolis",
                         {"nu": nu, "mass": body_mass, "center_of_gravity": r_g, "inertia_diagonal": inertia_diagonal,
                          "inertia_products": inertia_products},
                         {"C_RB": rigid_body_coriolis_casadi(body_mass, inertia_g, r_g, nu, coriolis)})


def hull_with_point_payload():
    """Hull mass plus a point payload (otter.m 94-98, 122-128); ``hull_mass``
    is handed on as a coupling for the added-mass slot's scaled
    derivatives, and ``payload_mass`` and ``payload_position`` for the restoring's payload trim (the vehicle
    owns the payload; the restoring reads it by name)."""
    cut = restrict(rigid_body_casadi(mass_properties="hull_with_payload", coriolis="co"), RIGID_BODY_OUTPUTS,
                   "hull_with_point_payload_cut")
    return with_passthrough(cut, "hull_with_point_payload", ["hull_mass", "payload_mass", "payload_position"])


def hull_with_point_payload_parameters():
    """The part's own declared parameters (``_HULL_WITH_POINT_PAYLOAD_OWN``);
    ``length``/``beam`` remain as inputs but are ``hull_form`` couplings."""
    by_name = {d.name: d for d in rigid_body_parameters("hull_with_payload")}
    return tuple(by_name[n] for n in _HULL_WITH_POINT_PAYLOAD_OWN)
