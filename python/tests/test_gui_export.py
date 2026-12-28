"""#902: a FlowNetwork exported as a GUI file solves like the network itself."""

from __future__ import annotations

import dataclasses
import json
import re
import warnings
from pathlib import Path

import pytest

import combaero as cb
from combaero.heat_transfer import ConvectiveSurface, RibbedModel, SmoothModel
from combaero.network import (
    CasingRadiation,
    ChannelElement,
    CombustorNode,
    DiameterDischargeCoefficientConnectionElement,
    EffectiveAreaConnectionElement,
    EffusionPlateElement,
    FilmCoolingElement,
    FlowNetwork,
    FuelBoundary,
    GasRadiation,
    HoleCd,
    ImpingementPlateElement,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    PressureLossElement,
    SlotFilmElement,
    ThermalWall,
    WallLayer,
)
from combaero.network.components import OrificeElement
from combaero.network.pressure_loss import (
    ConstantFractionLoss,
    ConstantHeadLoss,
    LinearThetaFractionLoss,
)
from gui.backend.export import FLOW_HANDLES, UnsupportedForGUIError, network_to_gui
from gui.backend.runner import NetworkRunner
from gui.backend.schemas import EffusionPlateData, FilmCoolingData, SlotFilmData

_REPO = Path(__file__).resolve().parents[2]
AIR = list(cb.mole_to_mass(cb.species.dry_air()))
CH4 = list(cb.species.to_mass(cb.species.pure_species("CH4")))


def _both(net: FlowNetwork) -> tuple[dict, dict, dict]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        doc = network_to_gui(net)
        direct = NetworkSolver(net).solve()
        res = NetworkRunner.from_dict(json.loads(json.dumps(doc))).solve(timeout=120.0)
    assert direct["__success__"], direct.get("__message__")
    assert res.success, res.message
    return doc, direct, res._raw


def _same(direct: dict, gui: dict, keys: list[str], rel: float = 1e-6) -> None:
    for k in keys:
        assert gui[k] == pytest.approx(direct[k], rel=rel, abs=1e-9), k


def test_handles_match_the_generated_table() -> None:
    table = json.loads(
        (_REPO / "gui" / "frontend" / "src" / "utils" / "nodeHandles.generated.json").read_text()
    )
    for kind, (out, inp) in FLOW_HANDLES.items():
        assert out in table[kind]["outlets"], kind
        # None on a kind with no inlets at all: it only supplies (a fuel boundary).
        assert inp in table[kind]["inlets"] or (inp is None and not table[kind]["inlets"]), kind
    assert "side-target" in table["momentum_chamber"]["inlets"]


def test_channel_with_surface_and_dh() -> None:
    net = FlowNetwork()
    net.add_node(PressureBoundary("a", Pt=2.0e5, Tt=600.0, Y=AIR))
    net.add_node(PressureBoundary("b", Pt=1.8e5, Tt=600.0, Y=AIR))
    net.add_element(
        ChannelElement(
            "c",
            "a",
            "b",
            length=0.4,
            diameter=0.03,
            Dh=0.02,
            roughness=2e-6,
            regime="compressible",
            surface=ConvectiveSurface(model=SmoothModel(), Nu_multiplier=1.3, f_multiplier=0.9),
        )
    )
    doc, d, g = _both(net)
    assert doc["nodes"][2]["data"]["Dh"] == 0.02
    _same(d, g, ["c.m_dot", "c.htc", "c.Nu"])


def test_burner_plenum_lossless_and_losses() -> None:
    net = FlowNetwork()
    net.add_node(PressureBoundary("air", Pt=2.5e5, Tt=390.0, Y=AIR))
    net.add_node(MassFlowBoundary("fuel", m_dot=0.002, Tt=300.0, Y=CH4))
    net.add_node(CombustorNode("burner", method="complete"))
    net.add_node(PlenumNode("plenum"))
    net.add_node(PressureBoundary("out", Pt=2.0e5, Tt=800.0, Y=AIR))
    net.add_element(
        PressureLossElement("loss", "air", "burner", correlation=ConstantFractionLoss(0.04))
    )
    net.add_element(LosslessConnectionElement("inj", "fuel", "burner"))
    net.add_element(
        PressureLossElement(
            "duct",
            "burner",
            "plenum",
            correlation=LinearThetaFractionLoss(k=0.3, xi0=0.01),
            theta_source="burner",
        )
    )
    net.add_element(
        PressureLossElement(
            "exit", "plenum", "out", correlation=ConstantHeadLoss(zeta=2.0, area=0.002), area=0.002
        )
    )
    doc, d, g = _both(net)
    kinds = {n["id"]: n["type"] for n in doc["nodes"]}
    assert kinds["inj"] == "lossless_connection" and kinds["plenum"] == "plenum"
    by_id = {e["id"]: e for e in doc["edges"]}
    assert by_id["e_plenum_exit"]["sourceHandle"] == "flow-right"
    assert by_id["e_inj_burner"]["sourceHandle"] is None
    _same(d, g, ["loss.m_dot", "exit.m_dot", "plenum.Tt", "plenum.Pt"])


def test_orifice_between_pipes() -> None:
    net = FlowNetwork()
    net.add_node(PressureBoundary("a", Pt=2.0e5, Tt=300.0, Y=AIR))
    net.add_node(PlenumNode("n1"))
    net.add_node(PlenumNode("n2"))
    net.add_node(PressureBoundary("b", Pt=1.95e5, Tt=300.0, Y=AIR))
    net.add_element(ChannelElement("up", "a", "n1", length=2.0, diameter=0.1))
    net.add_element(
        OrificeElement("plate", "n1", "n2", diameter=0.05, correlation="ReaderHarrisGallagher")
    )
    net.add_element(ChannelElement("down", "n2", "b", length=1.0, diameter=0.1))
    _, d, g = _both(net)
    _same(d, g, ["plate.m_dot", "plate.Cd", "plate.dP_tap"])


def test_merge_chamber_side_stream_uses_the_side_handle() -> None:
    net = FlowNetwork()
    net.add_node(PressureBoundary("main", Pt=1.5e5, Tt=500.0, Y=AIR))
    net.add_node(MassFlowBoundary("side", m_dot=0.05, Tt=320.0, Y=AIR))
    net.add_node(MomentumChamberNode("mix", main_inlet="m_in"))
    net.add_node(PressureBoundary("out", Pt=1.4e5, Tt=450.0, Y=AIR))
    net.add_element(ChannelElement("m_in", "main", "mix", length=0.2, diameter=0.05))
    net.add_element(ChannelElement("s_in", "side", "mix", length=0.2, diameter=0.02))
    net.add_element(ChannelElement("x", "mix", "out", length=0.2, diameter=0.05))
    doc, d, g = _both(net)
    by_id = {e["id"]: e for e in doc["edges"]}
    assert by_id["e_s_in_mix"]["targetHandle"] == "side-target"
    assert by_id["e_m_in_mix"]["targetHandle"] == "flow-target"
    _same(d, g, ["x.m_dot", "mix.Tt"], rel=1e-5)


def test_thermal_wall_with_a_material_layer() -> None:
    net = FlowNetwork()
    net.add_node(PressureBoundary("h_in", Pt=1.2e5, Tt=900.0, Y=AIR))
    net.add_node(PressureBoundary("h_out", Pt=1.1e5, Tt=900.0, Y=AIR))
    net.add_node(MassFlowBoundary("c_in", m_dot=0.02, Tt=350.0, Y=AIR))
    net.add_node(PressureBoundary("c_out", Pt=1.5e5, Tt=350.0, Y=AIR))
    net.add_element(
        ChannelElement(
            "hot",
            "h_in",
            "h_out",
            length=0.3,
            diameter=0.04,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    net.add_element(
        ChannelElement(
            "cold",
            "c_in",
            "c_out",
            length=0.3,
            diameter=0.01,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    net.add_wall(
        ThermalWall(
            "w",
            "hot",
            "cold",
            layers=[WallLayer(0.002, 20.0, material="ss310")],
            contact_area=0.01,
            orientation="opposed",
        )
    )
    doc, d, g = _both(net)
    wall = next(e for e in doc["edges"] if e["id"] == "w")
    assert wall["type"] == "thermal" and wall["data"]["layers"][0]["material"] == "ss310"
    _same(d, g, ["w.Q", "w.T_hot", "cold.m_dot"], rel=1e-5)


def test_what_has_no_gui_form_is_refused_and_named() -> None:
    net = FlowNetwork()
    net.add_node(PressureBoundary("a", Pt=2.0e5, Tt=300.0, Y=AIR))
    net.add_node(PressureBoundary("b", Pt=1.9e5, Tt=300.0, Y=AIR, coupling="static"))
    net.add_element(
        ChannelElement(
            "c",
            "a",
            "b",
            length=1.0,
            diameter=0.02,
            surface=ConvectiveSurface(area=0.1, model=RibbedModel()),
        )
    )
    with pytest.raises(UnsupportedForGUIError) as err:
        network_to_gui(net)
    text = str(err.value)
    assert "b: PressureBoundary coupling='static'" in text
    assert "c: RibbedModel surface" in text
    assert "c: an explicit convective area" in text


def test_a_wall_without_a_side_b_stream_is_refused() -> None:
    """#970: the GUI has no field for an adiabatic or heat-loss side yet."""
    net = FlowNetwork()
    net.add_node(PressureBoundary("a", Pt=2.0e5, Tt=600.0, Y=AIR))
    net.add_node(PressureBoundary("b", Pt=1.9e5, Tt=600.0, Y=AIR))
    net.add_element(
        ChannelElement(
            "c", "a", "b", length=1.0, diameter=0.02, surface=ConvectiveSurface(model=SmoothModel())
        )
    )
    net.add_wall(ThermalWall("w", "c", None, side_b="adiabatic", contact_area=0.01))
    with pytest.raises(UnsupportedForGUIError, match="w: a wall with no stream on side B"):
        network_to_gui(net)


def test_a_head_loss_area_must_be_the_element_area() -> None:
    """The GUI's loss element has one area for both (#902): refuse, don't
    approximate. A head loss's own serves both where the element has none
    (#1553)."""

    def net(area: float | None) -> FlowNetwork:
        g = FlowNetwork()
        g.add_node(PressureBoundary("a", Pt=2.0e5, Tt=300.0, Y=AIR))
        g.add_node(PressureBoundary("b", Pt=1.9e5, Tt=300.0, Y=AIR))
        loss = ConstantHeadLoss(zeta=2.0, area=0.002)
        g.add_element(PressureLossElement("x", "a", "b", correlation=loss, area=area))
        return g

    with pytest.raises(UnsupportedForGUIError, match="give the element area=0.002"):
        network_to_gui(net(0.003))
    for area in (None, 0.002):
        x = next(n for n in network_to_gui(net(area))["nodes"] if n["id"] == "x")
        assert x["data"]["area"] == 0.002


def test_an_inherited_loss_area_is_not_exported() -> None:
    """After a solve the element has its neighbour's: written as the user's it
    would no longer follow it."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2.0e5, Tt=300.0, Y=AIR))
    g.add_node(PlenumNode("p"))
    g.add_node(PressureBoundary("b", Pt=1.9e5, Tt=300.0, Y=AIR))
    loss = ConstantHeadLoss(zeta=2.0)
    g.add_element(PressureLossElement("y", "a", "p", correlation=loss, area=1e-3))
    g.add_element(PressureLossElement("x", "p", "b", correlation=loss))
    g.resolve_all_topology()
    assert g.elements["x"].area == 1e-3
    data = {n["id"]: n["data"] for n in network_to_gui(g)["nodes"]}
    assert data["y"]["area"] == 1e-3
    assert data["x"].get("area") is None


def test_layouts() -> None:
    net = FlowNetwork()
    net.add_node(PressureBoundary("a", Pt=2.0e5, Tt=300.0, Y=AIR))
    net.add_node(PressureBoundary("b", Pt=1.9e5, Tt=300.0, Y=AIR))
    net.add_element(ChannelElement("c", "a", "b", length=1.0, diameter=0.02))
    rows = {n["id"]: n["position"]["x"] for n in network_to_gui(net)["nodes"]}
    assert rows["a"] < rows["c"] < rows["b"]
    given = network_to_gui(
        net, layout={"a": (0, 0), "b": (9, 9), "c": (5, 5)}, labels={"c": "Pipe"}
    )
    assert {n["id"]: n["position"]["x"] for n in given["nodes"]} == {"a": 0, "b": 9, "c": 5}
    assert next(n for n in given["nodes"] if n["id"] == "c")["data"]["label"] == "Pipe"
    with pytest.raises(ValueError, match="no position"):
        network_to_gui(net, layout={"a": (0, 0)})


@pytest.mark.parametrize(("target", "branch"), [(1500.0, "lean"), (2000.0, "rich")])
def test_a_fuel_controller_round_trips(target: float, branch: str) -> None:
    """#892: exported as a fuel boundary naming its combustor -- not as the
    MassFlowBoundary it subclasses, which would fix the fuel flow -- and the
    GUI solve finds the same fuel flow on the same branch."""
    net = FlowNetwork()
    net.add_node(PressureBoundary("air", Pt=2.5e5, Tt=600.0, Y=AIR))
    net.add_node(
        FuelBoundary("fuel", combustor="burner", Tt_target=target, branch=branch, Tt=300.0, Y=CH4)
    )
    net.add_node(CombustorNode("burner"))
    net.add_node(PressureBoundary("out", Pt=2.3e5, Tt=target, Y=AIR))
    net.add_element(
        OrificeElement(
            "inlet", "air", "burner", diameter=0.06, Cd=0.8, correlation="fixed", in_pipe=False
        )
    )
    net.add_element(LosslessConnectionElement("inj", "fuel", "burner"))
    net.add_element(
        OrificeElement(
            "exit", "burner", "out", diameter=0.05, Cd=0.8, correlation="fixed", in_pipe=False
        )
    )
    doc, direct, gui = _both(net)
    fuel = next(n for n in doc["nodes"] if n["id"] == "fuel")
    assert fuel["type"] == "fuel_boundary"
    assert fuel["data"]["combustor_id"] == "burner"
    assert fuel["data"]["branch"] == branch
    _same(direct, gui, ["fuel.m_dot", "fuel.phi", "burner.Tt", "inlet.m_dot"])
    assert gui["burner.Tt"] == pytest.approx(target, abs=1e-3)


@pytest.mark.parametrize("eta", [{"eta_poly": 0.88}, {"eta_is": 0.85}])
def test_a_compressor_and_turbine_round_trip(eta: dict) -> None:
    """#893: exported as compressor / turbine nodes with their pressure ratio
    and efficiency; the GUI solve gives the direct solve's flow, Tt and power."""
    from combaero.network import CompressorElement, TurbineElement

    net = FlowNetwork()
    net.add_node(PressureBoundary("in", Pt=1.0e5, Tt=300.0, Y=AIR))
    net.add_node(PlenumNode("a"))
    net.add_node(PlenumNode("b"))
    net.add_node(PlenumNode("c"))
    net.add_node(PressureBoundary("out", Pt=1.6e5, Tt=300.0, Y=AIR))
    net.add_element(
        OrificeElement("o1", "in", "a", diameter=0.05, Cd=0.8, correlation="fixed", in_pipe=False)
    )
    net.add_element(CompressorElement("comp", "a", "b", 4.0, **eta))
    net.add_element(TurbineElement("turb", "b", "c", 2.0, **eta))
    net.add_element(
        OrificeElement("o2", "c", "out", diameter=0.05, Cd=0.8, correlation="fixed", in_pipe=False)
    )
    doc, direct, gui = _both(net)
    kinds = {n["id"]: n["type"] for n in doc["nodes"]}
    assert kinds["comp"] == "compressor" and kinds["turb"] == "turbine"
    comp = next(n for n in doc["nodes"] if n["id"] == "comp")["data"]
    assert comp["pressure_ratio"] == 4.0
    assert comp["efficiency_type"] == ("polytropic" if "eta_poly" in eta else "isentropic")
    _same(direct, gui, ["comp.m_dot", "b.Tt", "c.Tt", "comp.power", "turb.power"])


@pytest.mark.parametrize("model", ["lefebvre", "bordbar2021"])
def test_wall_radiation_round_trips(model: str) -> None:
    """#1071: each face's radiation has a GUI form, so it is exported, not
    dropped -- the emissivity model included."""
    net = FlowNetwork()
    net.add_node(PressureBoundary("h_in", Pt=1.2e5, Tt=1600.0, Y=AIR))
    net.add_node(PressureBoundary("h_out", Pt=1.1e5, Tt=1600.0, Y=AIR))
    net.add_node(MassFlowBoundary("c_in", m_dot=0.02, Tt=600.0, Y=AIR))
    net.add_node(PressureBoundary("c_out", Pt=1.5e5, Tt=600.0, Y=AIR))
    for eid, a, b, D in (("hot", "h_in", "h_out", 0.04), ("cold", "c_in", "c_out", 0.01)):
        net.add_element(
            ChannelElement(
                eid, a, b, length=0.3, diameter=D, surface=ConvectiveSurface(model=SmoothModel())
            )
        )
    net.add_wall(
        ThermalWall(
            "w",
            "hot",
            "cold",
            layers=[WallLayer(0.002, 20.0)],
            contact_area=0.01,
            radiation_a=(
                GasRadiation(beam_length=0.08, emissivity_model="bordbar2021")
                if model == "bordbar2021"
                else GasRadiation(beam_length=0.08, fuel_air_ratio=0.03)
            ),
            radiation_b=CasingRadiation(area_ratio=0.7),
        )
    )
    doc, d, g = _both(net)
    wall = next(e for e in doc["edges"] if e["id"] == "w")["data"]
    assert wall["radiation_a"]["kind"] == "gas" and wall["radiation_a"]["beam_length"] == 0.08
    assert wall["radiation_a"]["emissivity_model"] == model
    assert wall["radiation_b"] == {
        "kind": "casing",
        "area_ratio": 0.7,
        "emissivity_wall": 0.7,
        "emissivity_casing": 0.4,
        "T_casing": None,
    }
    _same(d, g, ["w.Q", "w.q_rad_a", "w.q_rad_b", "w.eps_g_a"], rel=1e-5)


# --- hole elements (#1104) --------------------------------------------------


def _chamber_net(hole: OrificeElement) -> FlowNetwork:
    """Coolant at 2.0 bar / 600 K through ``hole`` into a merge chamber of
    hot gas at about 1.95 bar / 1500 K (the issue's rig)."""
    net = FlowNetwork()
    net.add_node(PressureBoundary("cool", Pt=2.0e5, Tt=600.0, Y=AIR))
    net.add_node(MassFlowBoundary("gas_in", m_dot=1.0, Tt=1500.0, Y=AIR))
    net.add_node(PressureBoundary("exit", Pt=1.95e5, Tt=1500.0, Y=AIR))
    net.add_node(MomentumChamberNode("ch", area=0.01, main_inlet="feed"))
    net.add_element(LosslessConnectionElement("feed", "gas_in", "ch"))
    net.add_element(LosslessConnectionElement("tail", "ch", "exit"))
    net.add_element(hole)
    return net


def _data(doc: dict, nid: str, kind: str, schema: type) -> dict:
    """The node's data, checked to be of ``kind`` and to carry every field of
    its schema (the label aside): nothing left to the schema's defaults."""
    node = next(n for n in doc["nodes"] if n["id"] == nid)
    assert node["type"] == kind
    missing = set(schema.model_fields) - set(node["data"]) - {"label"}
    assert not missing, missing
    return node["data"]


def test_an_inclined_effusion_plate_with_radiation_round_trips() -> None:
    """Its own node, not an orifice of the equivalent bore: the Cd on one real
    hole with the inclined-inlet term, the gas side and the hot face's
    radiation all survive, so the GUI solve is the script's."""
    plate = EffusionPlateElement(
        "eff",
        "cool",
        "ch",
        hole_diameter=1.0e-3,
        wall_thickness=2.0e-3,
        pitch_x=6.0e-3,
        pitch_y=5.0e-3,
        panel_length=0.05,
        panel_width=0.04,
        angle_deg=30.0,
        internal_Nu_multiplier=1.1,
        wall_conductivity=15.0,
        gas_film="baldauf_sellers",
        gas_augmentation=1.3,
        gas_baseline="flat_plate",
        gas_start_length=0.02,
        turbulence_intensity=0.08,
        material="haynes230",
        radiation=GasRadiation(beam_length=0.05, emissivity_wall=0.8, fuel_air_ratio=0.03),
    )
    doc, d, g = _both(_chamber_net(plate))
    data = _data(doc, "eff", "effusion_plate", EffusionPlateData)
    assert data["hole_cd"]["correlation"] == "IdelchikThick"
    assert data["radiation"]["kind"] == "gas" and data["radiation"]["fuel_air_ratio"] == 0.03
    assert (data["gas_baseline"], data["material"]) == ("flat_plate", "haynes230")
    assert d["eff.Cd_inclination_applied"] == 1.0 and d["eff.q_rad_hot"] > 1.0e3
    _same(
        d,
        g,
        [
            "eff.m_dot",
            "eff.Cd",
            "eff.n_holes",
            "eff.T_wall_hot",
            "eff.T_wall_cold",
            "eff.q_wall",
            "eff.q_rad_hot",
            "eff.eta_film",
            "eff.T_wall_limit",
            "ch.Tt",
        ],
    )


def test_a_plate_given_by_its_area_exports_the_same_holes() -> None:
    """panel_area alone: the GUI takes a length and a width, and the square of
    that area holds the same holes (no length is read without a film)."""
    plate = EffusionPlateElement(
        "eff",
        "cool",
        "ch",
        hole_diameter=1.0e-3,
        wall_thickness=2.0e-3,
        pitch=6e-3,
        panel_area=2.5e-3,
    )
    doc, d, g = _both(_chamber_net(plate))
    data = _data(doc, "eff", "effusion_plate", EffusionPlateData)
    assert data["panel_length"] * data["panel_width"] == pytest.approx(2.5e-3, rel=1e-15)
    _same(d, g, ["eff.m_dot", "eff.Cd", "eff.n_holes", "eff.T_wall_hot"])


def test_a_shaped_film_row_with_exit_crossflow_round_trips() -> None:
    """A laidback fan-shaped row with Rowbury's exit-crossflow term: the hole
    geometry, the term and its region and orientation survive."""
    row = FilmCoolingElement(
        "film",
        "cool",
        "ch",
        hole_diameter=1.0e-3,
        holes_per_row=10,
        lateral_pitch=6.0e-3,
        wall_thickness=3.0e-3,
        n_rows=2,
        row_pitch=0.01,
        angle_deg=30.0,
        hole_type="shaped",
        area_ratio=3.5,
        breakout_width=2.94e-3,
        turbulence_intensity=0.06,
        exit_crossflow_region="pressure_surface",
        exit_crossflow_orientation_deg=15.0,
        hole_cd=HoleCd(exit_crossflow="rowbury_2001"),
    )
    doc, d, g = _both(_chamber_net(row))
    data = _data(doc, "film", "film_cooling", FilmCoolingData)
    assert data["hole_cd"]["exit_crossflow"] == "rowbury_2001"
    assert (data["hole_type"], data["n_rows"], data["row_pitch"]) == ("shaped", 2, 0.01)
    assert d["film.Cd_exit_crossflow_applied"] == 1.0
    _same(
        d,
        g,
        ["film.m_dot", "film.Cd", "film.Cd_base", "film.Cd_exit_crossflow_ratio", "ch.Tt"],
    )


def test_a_slot_film_feeding_a_filmed_wall_round_trips() -> None:
    """The slot is its own node and the wall downstream still names it as its
    film: the slot flow and the filmed wall's results are the script's."""
    net = FlowNetwork()
    net.add_node(PressureBoundary("hi", Pt=1.03e5, Tt=1600.0, Y=AIR))
    net.add_node(PressureBoundary("ho", Pt=1.0e5, Tt=1600.0, Y=AIR))
    net.add_node(PressureBoundary("cool", Pt=1.05e5, Tt=700.0, Y=AIR))
    net.add_node(PressureBoundary("ci", Pt=1.02e5, Tt=400.0, Y=AIR))
    net.add_node(PressureBoundary("co", Pt=1.0e5, Tt=400.0, Y=AIR))
    net.add_node(PlenumNode("g"))
    net.add_element(
        OrificeElement("hin", "hi", "g", diameter=0.03, Cd=0.8, correlation="fixed", in_pipe=False)
    )
    net.add_element(
        SlotFilmElement(
            "slot",
            "cool",
            "g",
            slot_height=1.0e-3,
            span=0.05,
            lip_thickness=1.5e-3,
            turbulence_intensity=0.1,
            C_m_multiplier=1.2,
            film_htc="seban1960",
            hole_cd=HoleCd(correlation="fixed", Cd=0.7),
        )
    )
    for eid, a, b, D in (("hch", "g", "ho", 0.04), ("cch", "ci", "co", 0.02)):
        net.add_element(
            ChannelElement(
                eid, a, b, length=0.2, diameter=D, surface=ConvectiveSurface(model=SmoothModel())
            )
        )
    net.add_wall(
        ThermalWall(
            "w",
            "hch",
            "cch",
            layers=[WallLayer(0.001, 20.0)],
            contact_area=0.05,
            film="slot",
            film_side="a",
            film_start=0.0,
            film_end=0.03,
        )
    )
    doc, d, g = _both(net)
    data = _data(doc, "slot", "slot_film", SlotFilmData)
    assert data["hole_cd"] == dataclasses.asdict(HoleCd(correlation="fixed", Cd=0.7))
    assert data["film_htc"] == "seban1960"
    assert next(e for e in doc["edges"] if e["id"] == "w")["data"]["film"] == "slot"
    assert d["w.eta_film"] > 0.0
    _same(
        d,
        g,
        ["slot.m_dot", "slot.Cd", "w.Q", "w.T_hot", "w.eta_film", "w.T_aw_a", "hch.m_dot"],
        rel=1e-5,
    )


def test_hole_elements_without_a_gui_form_are_refused_and_named() -> None:
    """No OrificeElement subclass is flattened to an orifice: a lone
    impingement row, the connection elements, a duct-fed panel, a hole-Cd
    choice the node does not offer and a geometry field it lacks are each
    refused with their names."""
    net = FlowNetwork()
    net.add_node(PressureBoundary("a", Pt=2.0e5, Tt=600.0, Y=AIR))
    net.add_node(PressureBoundary("b", Pt=1.9e5, Tt=600.0, Y=AIR))
    net.add_element(
        ImpingementPlateElement(
            "jet",
            "a",
            "b",
            d_jet=2.54e-3,
            xn_d=5.0,
            yn_d=4.0,
            z_d=2.0,
            span=0.1,
            plate_thickness=2.54e-3,
        )
    )
    net.add_element(EffectiveAreaConnectionElement("ea", "a", "b", effective_area=1e-4))
    net.add_element(DiameterDischargeCoefficientConnectionElement("dd", "a", "b", 0.01, Cd=0.7))
    net.add_element(
        FilmCoolingElement(
            "film",
            "a",
            "b",
            hole_diameter=1e-3,
            holes_per_row=10,
            lateral_pitch=6e-3,
            wall_thickness=3e-3,
            hole_cd=HoleCd(correlation="IdelchikRounded"),
        )
    )
    net.add_element(
        SlotFilmElement(
            "slot", "a", "b", slot_height=1e-3, span=0.05, lip_thickness=1e-3, edge_radius=2e-4
        )
    )
    net.add_element(
        EffusionPlateElement(
            "duct",
            "a",
            "b",
            hole_diameter=1e-3,
            wall_thickness=2e-3,
            pitch=6e-3,
            panel_area=2.5e-3,
            crossflow_segments=("s1", "s2"),
            film_direction="against_coolant",
        )
    )
    with pytest.raises(UnsupportedForGUIError) as err:
        network_to_gui(net)
    text = str(err.value)
    assert "jet: a lone ImpingementPlateElement row" in text
    assert "impingement_array composite" in text
    assert "ea: element type EffectiveAreaConnectionElement" in text
    assert "dd: element type DiameterDischargeCoefficientConnectionElement" in text
    assert "film: hole_cd.correlation='IdelchikRounded' (the GUI's film_cooling node offers" in text
    assert "slot: SlotFilmElement edge_radius=0.0002 (no field on the GUI's slot_film" in text
    assert "duct: a duct-fed EffusionPlateElement (crossflow_segments)" in text
    assert "effusion_liner composite" in text
    assert "duct: EffusionPlateElement film_direction='against_coolant'" in text
    # Problems aside, none of them is written as an orifice either.
    from gui.backend.export import _element

    kinds = {eid: _element(eid, el, []) for eid, el in net.elements.items()}
    assert all(r is None or r[0] != "orifice" for r in kinds.values()), kinds


@pytest.mark.parametrize(
    ("spec", "name"),
    [
        (HoleCd(inlet_crossflow="mcgreehan_schotsch"), "inlet_crossflow"),
        (HoleCd(supply_drive="static"), "supply_drive"),
        (HoleCd(supply_recovery=0.5), "supply_recovery"),
    ],
)
def test_a_hole_cd_option_with_no_gui_field_is_refused_by_name(spec: HoleCd, name: str) -> None:
    """The plenum-fed hole nodes have no select for the supply-side terms:
    anything but their neutral value is named, never written unseen. (The
    elements refuse these on a plenum-fed hole themselves; the export's
    check is the guard for a spec the element accepts.)"""
    from gui.backend.export import _hole_cd

    problems: list[str] = []
    _hole_cd("eff", "effusion_plate", spec, problems)
    assert problems == [
        f"eff: hole_cd.{name}={getattr(spec, name)!r} (no field on the GUI's effusion_plate node)"
    ]


def test_the_hole_cd_table_matches_the_inspectors_rules() -> None:
    """export._HOLE_CD_GUI is the Inspector's HOLE_CD_RULES (holeCd.ts) for
    the node types it exports: the same choices per field, and a field the
    Inspector shows no select for is absent (only its neutral values pass)."""
    from gui.backend.export import _HOLE_CD_GUI

    ts = (_REPO / "gui" / "frontend" / "src" / "utils" / "holeCd.ts").read_text()
    consts = {
        name: re.findall(r'"([^"]+)"', body)
        for name, body in re.findall(r"const (\w+): \w+\[\] = (\[.*?\]);", ts, re.S)
    }
    fields = {
        "correlations": "correlation",
        "inclination": "inclination",
        "inletCrossflow": "inlet_crossflow",
        "exitCrossflow": "exit_crossflow",
    }
    for kind, offered in _HOLE_CD_GUI.items():
        block = re.search(rf"\n\t{kind}: \{{(.*?)\n\t\}},", ts, re.S)
        assert block, kind
        for ts_key, field in fields.items():
            value = re.search(rf"\b{ts_key}: (\[.*?\]|\w+)", block.group(1), re.S)
            assert value, (kind, ts_key)
            text = value.group(1)
            choices = consts[text] if text in consts else re.findall(r'"([^"]+)"', text)
            got = {v for v in offered.get(field, ()) if v is not None}
            assert got == set(choices), (kind, field)


@pytest.mark.parametrize(
    ("spec", "edge"),
    [
        (HoleCd(correlation="IdelchikRounded", far_edge="same"), {"edge_radius": 0.002}),
        (HoleCd(correlation="IdelchikRounded"), {"edge_radius": 0.002, "plate_thickness": 0.02}),
        (HoleCd(correlation="fixed", Cd=0.8, Cd_reverse=0.6), {}),
    ],
)
def test_a_reversed_orifices_edge_choices_round_trip(spec: HoleCd, edge: dict) -> None:
    net = FlowNetwork()
    net.add_node(PressureBoundary("lo", Pt=1.0e5, Tt=300.0))
    net.add_node(PressureBoundary("hi", Pt=1.3e5, Tt=300.0))
    net.add_element(OrificeElement("x", "lo", "hi", diameter=0.01, hole_cd=spec, **edge))
    doc, d, g = _both(net)
    data = next(n for n in doc["nodes"] if n["id"] == "x")["data"]
    assert data["hole_cd"]["far_edge"] == spec.far_edge
    assert data["hole_cd"]["Cd_reverse"] == spec.Cd_reverse
    assert d["x.m_dot"] < 0.0
    assert d["x.Cd_entry_reversed"] == 1.0
    _same(d, g, ["x.m_dot", "x.Cd"])


def test_a_film_nodes_far_edge_has_no_field_and_is_refused() -> None:
    row = FilmCoolingElement(
        "film",
        "cool",
        "ch",
        hole_diameter=1.0e-3,
        holes_per_row=10,
        lateral_pitch=3.0e-3,
        wall_thickness=3.0e-3,
        hole_cd=HoleCd(far_edge="same"),
    )
    with pytest.raises(UnsupportedForGUIError, match="hole_cd.far_edge='same'"):
        network_to_gui(_chamber_net(row))
