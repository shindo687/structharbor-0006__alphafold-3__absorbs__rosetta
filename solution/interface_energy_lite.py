"""Bounded, clean-room protein interface energy decomposition.

This module intentionally depends only on the Python standard library.  It is
an independent educational potential and is not a Ref2015 implementation.

In addition to the original :func:`score_interface` API, the module exposes two
forward-mode automatic-differentiation helpers:

``score_interface_parameter_value_and_grad(packet)``
    Returns bound, unbound, and bound-minus-unbound values plus their gradients
    with respect to the eight entries of ``packet["parameters"]``.  Derivatives
    use the raw parameter coordinates and the stable order in
    ``PARAMETER_ORDER``; they are not log-parameter or normalized derivatives.

``score_interface_parameter_jvp(packet, tangent)``
    Returns the same values and their Jacobian-vector products for one tangent
    dictionary in those raw parameter coordinates.

Both helpers differentiate the exact five-term educational potential evaluated
by ``score_interface``.  Atom coordinates, atom properties, chain groups, and
the bound-to-unbound translation are held fixed.  ``compute_forces`` is still
validated but does not change a parameter derivative; coordinate forces remain
available only through ``score_interface``.  These helpers do not differentiate
Rosetta, AlphaFold, Ref2015, structure generation, or a relaxation trajectory,
and make no numerical-equivalence claim about them.
"""

from __future__ import absolute_import, division, print_function

import math


TERM_NAMES = ("lj_repulsive", "lj_attractive", "coulomb", "hbond", "sasa")
PARAMETER_ORDER = (
    "cutoff", "switch_distance", "dielectric", "probe_radius",
    "solvation_gamma", "hbond_strength", "hbond_distance", "hbond_width",
)
PARAMETER_NAMES = set(PARAMETER_ORDER)
ATOM_NAMES = {
    "id", "chain", "residue", "coord", "sigma", "epsilon", "charge",
    "sasa_radius", "donor_direction", "acceptor_direction",
}


class _Dual:
    """A dense forward-mode dual number with a fixed tangent coordinate."""

    __slots__ = ("value", "tangent")

    def __init__(self, value, tangent):
        self.value = float(value)
        self.tangent = tuple(float(item) for item in tangent)

    def _coerce(self, other):
        if isinstance(other, _Dual):
            if len(other.tangent) != len(self.tangent):
                raise ValueError("dual tangent dimensions differ")
            return other
        return _Dual(other, (0.0,) * len(self.tangent))

    def __add__(self, other):
        other = self._coerce(other)
        return _Dual(self.value + other.value,
                     tuple(a + b for a, b in zip(self.tangent, other.tangent)))

    __radd__ = __add__

    def __sub__(self, other):
        other = self._coerce(other)
        return _Dual(self.value - other.value,
                     tuple(a - b for a, b in zip(self.tangent, other.tangent)))

    def __rsub__(self, other):
        other = self._coerce(other)
        return other.__sub__(self)

    def __mul__(self, other):
        other = self._coerce(other)
        return _Dual(
            self.value * other.value,
            tuple(a * other.value + b * self.value
                  for a, b in zip(self.tangent, other.tangent)),
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self._coerce(other)
        if other.value == 0.0:
            raise ValueError("division by zero in parameter AD")
        denominator = other.value * other.value
        return _Dual(
            self.value / other.value,
            tuple((a * other.value - b * self.value) / denominator
                  for a, b in zip(self.tangent, other.tangent)),
        )

    def __rtruediv__(self, other):
        other = self._coerce(other)
        return other.__truediv__(self)

    def __pow__(self, exponent):
        if not isinstance(exponent, (int, float)) or isinstance(exponent, bool):
            return NotImplemented
        value = self.value ** exponent
        if exponent == 0:
            factor = 0.0
        else:
            factor = exponent * (self.value ** (exponent - 1))
        return _Dual(value, tuple(factor * item for item in self.tangent))

    def __neg__(self):
        return _Dual(-self.value, tuple(-item for item in self.tangent))


def _primal(value):
    return value.value if isinstance(value, _Dual) else value


def _exp(value):
    if not isinstance(value, _Dual):
        return math.exp(value)
    primal = math.exp(value.value)
    return _Dual(primal, tuple(primal * item for item in value.tangent))


def _number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _vector(value, field, *, allow_none=False):
    if value is None and allow_none:
        return None
    if not isinstance(value, list) or len(value) != 3 or not all(_number(x) for x in value):
        raise ValueError(f"{field} must be a finite length-three list")
    return tuple(float(x) for x in value)


def _unit(value, field):
    vector = _vector(value, field)
    norm = math.sqrt(sum(x * x for x in vector))
    if norm <= 1.0e-12:
        raise ValueError(f"{field} must be nonzero")
    return tuple(x / norm for x in vector)


def _positive(value, field, upper):
    if not _number(value) or not 0.0 < float(value) <= upper:
        raise ValueError(f"{field} is outside the supported range")
    return float(value)


def _validate(packet):
    expected = {
        "name", "atoms", "group_a", "group_b", "separation_distance",
        "separation_direction", "parameters", "compute_forces",
    }
    if not isinstance(packet, dict) or set(packet) != expected:
        raise ValueError("packet fields differ from the interface_energy_lite schema")
    name = packet["name"]
    allowed = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.-"
    if not isinstance(name, str) or not name or len(name) > 80 or any(c not in allowed for c in name):
        raise ValueError("invalid packet name")
    atoms = packet["atoms"]
    if not isinstance(atoms, list) or not 2 <= len(atoms) <= 160:
        raise ValueError("atoms must contain between 2 and 160 entries")
    if not isinstance(packet["compute_forces"], bool):
        raise ValueError("compute_forces must be boolean")
    if packet["compute_forces"] and len(atoms) > 24:
        raise ValueError("force evaluation is bounded to 24 atoms")

    identifiers = set()
    normalized = []
    for index, atom in enumerate(atoms):
        if not isinstance(atom, dict) or set(atom) != ATOM_NAMES:
            raise ValueError(f"atom {index} fields differ from the schema")
        identifier = atom["id"]
        chain = atom["chain"]
        residue = atom["residue"]
        if not isinstance(identifier, str) or not identifier or identifier in identifiers:
            raise ValueError("atom ids must be unique nonempty strings")
        identifiers.add(identifier)
        if not isinstance(chain, str) or not chain or len(chain) > 8:
            raise ValueError("invalid chain id")
        if not isinstance(residue, str) or not residue or len(residue) > 32:
            raise ValueError("invalid residue id")
        coord = _vector(atom["coord"], f"atom {index} coord")
        if any(abs(x) > 10000.0 for x in coord):
            raise ValueError("coordinate magnitude exceeds the bounded contract")
        donor = atom["donor_direction"]
        acceptor = atom["acceptor_direction"]
        normalized.append({
            "id": identifier,
            "chain": chain,
            "residue_key": f"{chain}:{residue}",
            "coord": coord,
            "sigma": _positive(atom["sigma"], "sigma", 20.0),
            "epsilon": _positive(atom["epsilon"], "epsilon", 100.0),
            "charge": float(atom["charge"]) if _number(atom["charge"]) else None,
            "sasa_radius": _positive(atom["sasa_radius"], "sasa_radius", 10.0),
            "donor": None if donor is None else _unit(donor, "donor_direction"),
            "acceptor": None if acceptor is None else _unit(acceptor, "acceptor_direction"),
        })
        if normalized[-1]["charge"] is None or abs(normalized[-1]["charge"]) > 10.0:
            raise ValueError("charge is outside the supported range")

    chains = {atom["chain"] for atom in normalized}
    groups = []
    for field in ("group_a", "group_b"):
        group = packet[field]
        if (not isinstance(group, list) or not group
                or any(not isinstance(chain, str) or not chain for chain in group)
                or len(set(group)) != len(group)):
            raise ValueError(f"{field} must be a nonempty unique chain list")
        groups.append(set(group))
    if groups[0] & groups[1] or groups[0] | groups[1] != chains:
        raise ValueError("chain groups must be disjoint and cover every atom chain")
    distance = packet["separation_distance"]
    if not _number(distance) or not 0.0 < float(distance) <= 200.0:
        raise ValueError("invalid separation distance")
    direction = _unit(packet["separation_direction"], "separation_direction")

    supplied = packet["parameters"]
    if not isinstance(supplied, dict) or set(supplied) != PARAMETER_NAMES:
        raise ValueError("parameter fields differ from the schema")
    parameters = {
        "cutoff": _positive(supplied["cutoff"], "cutoff", 50.0),
        "switch_distance": _positive(supplied["switch_distance"], "switch_distance", 50.0),
        "dielectric": _positive(supplied["dielectric"], "dielectric", 1000.0),
        "probe_radius": _positive(supplied["probe_radius"], "probe_radius", 10.0),
        "solvation_gamma": _positive(supplied["solvation_gamma"], "solvation_gamma", 10.0),
        "hbond_strength": _positive(supplied["hbond_strength"], "hbond_strength", 100.0),
        "hbond_distance": _positive(supplied["hbond_distance"], "hbond_distance", 10.0),
        "hbond_width": _positive(supplied["hbond_width"], "hbond_width", 10.0),
    }
    if parameters["switch_distance"] >= parameters["cutoff"]:
        raise ValueError("switch_distance must be smaller than cutoff")
    return normalized, groups[1], float(distance), direction, parameters


def _switch(distance, parameters):
    start = parameters["switch_distance"]
    cutoff = parameters["cutoff"]
    if distance <= _primal(start):
        return 1.0
    if distance >= _primal(cutoff):
        return 0.0
    fraction = (distance - start) / (cutoff - start)
    return 1.0 - 3.0 * fraction * fraction + 2.0 * fraction * fraction * fraction


def _oriented_hbond(donor, acceptor, unit_delta, distance, scale, parameters):
    if donor is None or acceptor is None:
        return 0.0
    donor_cosine = max(0.0, sum(donor[k] * unit_delta[k] for k in range(3)))
    acceptor_cosine = max(0.0, -sum(acceptor[k] * unit_delta[k] for k in range(3)))
    offset = (distance - parameters["hbond_distance"]) / parameters["hbond_width"]
    radial = _exp(-0.5 * offset * offset)
    return (-parameters["hbond_strength"] * radial * donor_cosine ** 2
            * acceptor_cosine ** 2 * scale)


def _state(atoms, coordinates, parameters):
    totals = {name: 0.0 for name in TERM_NAMES}
    residues = sorted({atom["residue_key"] for atom in atoms})
    contributions = {key: {name: 0.0 for name in TERM_NAMES} for key in residues}
    occlusion = [0.0] * len(atoms)
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            delta = tuple(coordinates[j][k] - coordinates[i][k] for k in range(3))
            distance2 = sum(value * value for value in delta)
            if distance2 <= 1.0e-16:
                raise ValueError("coincident atoms are not supported")
            distance = math.sqrt(distance2)
            unit_delta = tuple(value / distance for value in delta)
            scale = _switch(distance, parameters)
            sigma = 0.5 * (atoms[i]["sigma"] + atoms[j]["sigma"])
            epsilon = math.sqrt(atoms[i]["epsilon"] * atoms[j]["epsilon"])
            ratio = sigma / distance
            pair = {
                "lj_repulsive": 4.0 * epsilon * ratio ** 12 * scale,
                "lj_attractive": -4.0 * epsilon * ratio ** 6 * scale,
                "coulomb": (332.06371 * atoms[i]["charge"] * atoms[j]["charge"]
                            / (parameters["dielectric"] * distance) * scale),
                "hbond": (
                    _oriented_hbond(atoms[i]["donor"], atoms[j]["acceptor"],
                                    unit_delta, distance, scale, parameters)
                    + _oriented_hbond(atoms[j]["donor"], atoms[i]["acceptor"],
                                      tuple(-value for value in unit_delta), distance,
                                      scale, parameters)
                ),
            }
            for term, value in pair.items():
                totals[term] += value
                contributions[atoms[i]["residue_key"]][term] += 0.5 * value
                contributions[atoms[j]["residue_key"]][term] += 0.5 * value
            reach = (atoms[i]["sasa_radius"] + atoms[j]["sasa_radius"]
                     + 2.0 * parameters["probe_radius"])
            overlap = _exp(-((distance / reach) ** 6))
            occlusion[i] += overlap
            occlusion[j] += overlap
    for index, atom in enumerate(atoms):
        expanded = atom["sasa_radius"] + parameters["probe_radius"]
        energy = (parameters["solvation_gamma"] * 4.0 * math.pi * expanded ** 2
                  * _exp(-occlusion[index]))
        totals["sasa"] += energy
        contributions[atom["residue_key"]]["sasa"] += energy
    return totals, contributions


def _evaluate(atoms, coordinates, moving_group, distance, direction, parameters):
    unbound = []
    for atom, coord in zip(atoms, coordinates):
        if atom["chain"] in moving_group:
            unbound.append(tuple(coord[k] + distance * direction[k] for k in range(3)))
        else:
            unbound.append(coord)
    bound_terms, bound_residues = _state(atoms, coordinates, parameters)
    unbound_terms, unbound_residues = _state(atoms, unbound, parameters)
    delta_terms = {name: bound_terms[name] - unbound_terms[name] for name in TERM_NAMES}
    return bound_terms, unbound_terms, delta_terms, bound_residues, unbound_residues


def score_interface(packet):
    """Validate and score one interface-energy-lite packet."""
    atoms, moving_group, distance, direction, parameters = _validate(packet)
    coordinates = [atom["coord"] for atom in atoms]
    bound, unbound, delta, bound_residues, unbound_residues = _evaluate(
        atoms, coordinates, moving_group, distance, direction, parameters
    )
    per_residue = []
    for key in sorted(bound_residues):
        terms = {name: bound_residues[key][name] - unbound_residues[key][name]
                 for name in TERM_NAMES}
        per_residue.append({"residue": key, "terms": terms, "total": sum(terms.values())})

    forces = None
    if packet["compute_forces"]:
        step = 1.0e-5
        forces = []
        for atom_index in range(len(atoms)):
            row = []
            for axis in range(3):
                plus = list(coordinates)
                minus = list(coordinates)
                plus_coord = list(coordinates[atom_index])
                minus_coord = list(coordinates[atom_index])
                plus_coord[axis] += step
                minus_coord[axis] -= step
                plus[atom_index] = tuple(plus_coord)
                minus[atom_index] = tuple(minus_coord)
                plus_delta = _evaluate(atoms, plus, moving_group, distance,
                                       direction, parameters)[2]
                minus_delta = _evaluate(atoms, minus, moving_group, distance,
                                        direction, parameters)[2]
                row.append(-(sum(plus_delta.values()) - sum(minus_delta.values()))
                           / (2.0 * step))
            forces.append(row)
    return {
        "bound": {"terms": bound, "total": sum(bound.values())},
        "unbound": {"terms": unbound, "total": sum(unbound.values())},
        "delta": {"terms": delta, "total": sum(delta.values())},
        "per_residue": per_residue,
        "forces": forces,
    }


def _make_parameter_duals(parameters, tangent):
    result = {}
    for index, name in enumerate(PARAMETER_ORDER):
        coordinate = [0.0] * len(PARAMETER_ORDER)
        coordinate[index] = tangent[index]
        result[name] = _Dual(parameters[name], coordinate)
    return result


def _dual_section(terms):
    """Serialize a term dictionary containing dual or ordinary scalars."""
    result_terms = {}
    total = _Dual(0.0, (0.0,) * len(PARAMETER_ORDER))
    for name in TERM_NAMES:
        value = terms[name]
        value = _as_parameter_dual(value)
        result_terms[name] = {"value": value.value,
                              "gradient": list(value.tangent)}
        total = total + value
    return {
        "terms": result_terms,
        "total": {"value": total.value, "gradient": list(total.tangent)},
    }


def _as_parameter_dual(value):
    if isinstance(value, _Dual):
        return value
    return _Dual(value, (0.0,) * len(PARAMETER_ORDER))


def _parameter_sections(packet, tangent):
    """Evaluate bound, unbound, and delta terms on one parameter tangent."""
    atoms, moving_group, distance, direction, parameters = _validate(packet)
    if len(tangent) != len(PARAMETER_ORDER):
        raise ValueError("parameter tangent must have eight entries")
    if any(not _number(item) for item in tangent):
        raise ValueError("parameter tangent must contain finite real values")
    dual_parameters = _make_parameter_duals(parameters, tangent)
    coordinates = [atom["coord"] for atom in atoms]
    bound, unbound, delta, _, _ = _evaluate(
        atoms, coordinates, moving_group, distance, direction, dual_parameters
    )
    return {
        "bound": _dual_section(bound),
        "unbound": _dual_section(unbound),
        "delta": _dual_section(delta),
    }


def score_interface_parameter_value_and_grad(packet):
    """Return parameter values and the full gradient of the interface energy.

    The derivative coordinates are the eight raw positive values in
    ``PARAMETER_ORDER``.  For every bound/unbound/delta term and total, the
    result contains ``{"value": float, "gradient": [float, ...]}``.  The
    packet's atom coordinates and all atom properties are constants for this
    derivative.  This is a clean-room derivative of this module's educational
    potential only; it is not a derivative of Rosetta, Ref2015, AlphaFold
    inference, or a structure-relaxation trajectory.
    """
    # Each parameter receives one distinct tangent component.  A single
    # evaluation therefore carries the full eight-coordinate gradient.
    sections = _parameter_sections(packet, [1.0] * len(PARAMETER_ORDER))
    result = {"parameter_order": list(PARAMETER_ORDER)}
    result.update(sections)
    return result


def score_interface_parameter_jvp(packet, tangent):
    """Return values and one JVP for a raw parameter tangent.

    ``tangent`` is a dictionary with exactly the eight keys in
    ``PARAMETER_ORDER``.  The output schema matches
    :func:`score_interface_parameter_value_and_grad`, except each scalar uses
    ``{"value": float, "jvp": float}``.  Coordinates and atom properties are
    held fixed.  This remains a derivative of the bounded educational
    potential, never of a licensed Rosetta runtime or Ref2015.
    """
    if not isinstance(tangent, dict) or set(tangent) != PARAMETER_NAMES:
        raise ValueError("parameter tangent keys differ from the parameter schema")
    vector = [tangent[name] for name in PARAMETER_ORDER]
    sections = _parameter_sections(packet, vector)
    result = {"parameter_order": list(PARAMETER_ORDER)}
    for section_name in ("bound", "unbound", "delta"):
        source = sections[section_name]
        result[section_name] = {"terms": {}, "total": {}}
        for term in TERM_NAMES:
            item = source["terms"][term]
            result[section_name]["terms"][term] = {
                "value": item["value"],
                "jvp": sum(item["gradient"]),
            }
        item = source["total"]
        result[section_name]["total"] = {
            "value": item["value"],
            "jvp": sum(item["gradient"]),
        }
    return result
