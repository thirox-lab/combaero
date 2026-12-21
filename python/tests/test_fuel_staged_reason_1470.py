"""A fuel solve refused on the other branch says why the fuel-fixed stage failed (#1470).

The split-tee premix of #1470: fuel splits in tee ``tf`` into ``f1`` and ``f2``,
each merging with air before the burner. Its lean root needs air to run back
through ``f2`` into the fuel tee: with IdealMomentumTeeElement junctions, which
reverse ports, ``f2`` carries -1.75e-3 kg/s against 1.80e-3 kg/s of fuel, and
all 13 nudges of #1470 converge lean. A declared-direction junction
(MultiPortChamberElement) does not reverse a port, so the fuel-fixed stage
stops with the junction named, and the plain cold chain then lands on the rich
root, which is refused. Before #1470 the final message said only that the root
was rich; the junction's reason was lost with the stage.
"""

import warnings

import combaero as cb
import combaero.network as cbn
from combaero.network import NetworkSolver

_Y_AIR = list(cb.species.dry_air_mass())
_Y_CH4 = list(cb.species.to_mass(cb.species.pure_species("CH4")))
_ORIFICE = {"Cd": 0.8, "correlation": "fixed", "in_pipe": False}


def _split_tee_premix(junction: str) -> cbn.FlowNetwork:
    g = cbn.FlowNetwork()
    g.add_node(cbn.PressureBoundary("air", Pt=4.6e5, Tt=650.0, Y=_Y_AIR))
    g.add_node(
        cbn.FuelBoundary(
            "fuel", combustor="burner", Tt_target=1200.0, Tt=300.0, Y=_Y_CH4, branch="lean"
        )
    )
    g.add_node(cbn.PlenumNode("airp"))
    for n in ("a1", "a2", "fuelp", "f1", "f2", "g1", "g2", "pm1", "pm2"):
        g.add_node(cbn.MomentumChamberNode(n, area=2e-3))
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("out", Pt=4.2e5, Tt=300.0, Y=_Y_AIR))
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", diameter=0.03, **_ORIFICE))
    g.add_element(cbn.LosslessConnectionElement("a_1", "airp", "a1"))
    g.add_element(cbn.LosslessConnectionElement("a_2", "airp", "a2"))
    g.add_element(cbn.LosslessConnectionElement("inj", "fuel", "fuelp"))
    g.add_element(cbn.LosslessConnectionElement("l1", "f1", "g1"))
    g.add_element(cbn.LosslessConnectionElement("l2", "f2", "g2"))

    def tee(id_: str, ins: list[str], outs: list[str], direction: str) -> cbn.NetworkElement:
        # The run at 0 deg, the side port at 90 deg.
        kw = {
            "id": id_,
            "inlet_nodes": ins,
            "outlet_nodes": outs,
            "inlet_angles_deg": [0.0, 90.0][: len(ins)],
            "outlet_angles_deg": [0.0, 90.0][: len(outs)],
            "port_areas": [2e-3] * 3,
        }
        if junction == "ideal":
            return cbn.IdealMomentumTeeElement(**kw)
        return cbn.MultiPortChamberElement(**kw, flow_direction=direction, strict=False)

    g.add_element(tee("tf", ["fuelp"], ["f1", "f2"], "branch"))
    g.add_element(tee("t1", ["a1", "g1"], ["pm1"], "merge"))
    g.add_element(tee("t2", ["g2", "a2"], ["pm2"], "merge"))
    g.add_element(cbn.OrificeElement("b1", "pm1", "burner", diameter=0.03, **_ORIFICE))
    g.add_element(cbn.OrificeElement("b2", "pm2", "burner", diameter=0.03, **_ORIFICE))
    g.add_element(cbn.OrificeElement("e_out", "burner", "out", diameter=0.03, **_ORIFICE))
    return g


def _solve(junction: str) -> dict[str, object]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return NetworkSolver(_split_tee_premix(junction)).solve(timeout=60.0)


def test_the_lean_root_reverses_the_fuel_tee_leg() -> None:
    """With reversing junctions the lean root exists, and f2 runs backwards."""
    r = _solve("ideal")
    assert r["__success__"], r["__message__"]
    assert float(r["fuel.phi"]) < 1.0
    assert float(r["l2.m_dot"]) < -0.5 * float(r["fuel.m_dot"])


def test_a_refused_rich_root_names_the_junction_the_lean_stage_stopped_at() -> None:
    r = _solve("mpce")
    assert not r["__success__"]
    msg = " ".join(str(r["__message__"]).split())
    assert "the root found is rich" in msg
    assert "[Fuel-fixed stage: the solve with each fuel flow held at its start failed:" in msg
    assert "MultiPortChamberElement 'tf' (flow_direction='branch') holds port(s) ['f2']" in msg
