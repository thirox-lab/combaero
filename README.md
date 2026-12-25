# CombAero

**Flow, heat and combustion networks for gas turbine combustors and cooling systems: a C++17 library with Python bindings and a drag-and-drop GUI.**

Draw or script a network of pipes, orifices, cooling features, burners and walls. CombAero solves its flows, pressures, temperatures and gas compositions together, with analytic derivatives throughout, and tells you where a correlation has left the range it was measured in.

| Use it for | Not for |
|---|---|
| Sizing and flow splits of combustor liners, secondary air and cooling circuits | Flow fields inside a component: that is CFD |
| Metal temperatures with convection, impingement, film, effusion, radiation and conduction through layered walls | Transients: networks are steady |
| Flame temperature and burned gas, complete or in partial equilibrium | Reaction kinetics, emissions, dissociation |
| Quick property, nozzle, pipe, orifice and heat transfer calculations | Liquids and two-phase flow: the gas is ideal |

## Install

Python 3.12 or newer, on Linux, macOS or Windows; we recommend [uv](https://docs.astral.sh/uv/).

```bash
uv pip install combaero        # the library
uv pip install combaero-gui    # the GUI (brings the library), then run: combaero-gui
```

## A first network

Air at 3 bar and 700 K runs through a feed pipe into a manifold, and out through an orifice:

```python
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

net = FlowNetwork()
net.add_node(PressureBoundary("supply", Pt=3.0e5, Tt=700.0))  # Pa, K; air by default
net.add_node(PlenumNode("manifold"))
net.add_node(PressureBoundary("outlet", Pt=1.0e5, Tt=300.0))
net.add_element(ChannelElement("feed", "supply", "manifold", length=1.0, diameter=0.02))
net.add_element(OrificeElement("jet", "manifold", "outlet", diameter=0.01))

result = NetworkSolver(net).solve()
print(result["__success__"], result["__message__"])
print(f"{result['jet.m_dot'] * 1e3:.1f} g/s, manifold at {result['manifold.Pt'] / 1e5:.2f} bar")
print(f"Cd {result['jet.Cd']:.3f}, throat Mach {result['jet.mach_throat']:.2f}")
```

```text
True The solution converged.
29.1 g/s, manifold at 2.97 bar
Cd 0.613, throat Mach 1.00
```

Every result carries its element's or node's name. A failed solve returns `__success__ = False` and a message that says why.

## Without a network

The kernels under the network are functions of their own, in SI units:

```python
import combaero as cb

# Burn methane in air: adiabatic flame temperature.
mix = cb.State().set_TPX(300.0, 101325.0, "CH4:1, O2:2, N2:7.52")
burned = cb.complete_combustion(mix.T, mix.X)
print(f"{burned.T:.0f} K")

# Air at 700 K and 3 bar.
air = cb.species.dry_air()
print(f"{cb.density(700.0, 3.0e5, air):.3f} kg/m3, cp {cb.cp_mass(700.0, air):.0f} J/(kg K)")
```

```text
2327 K
1.493 kg/m3, cp 1075 J/(kg K)
```

## The GUI

![A small combustor in the GUI: air splits between burner and dilution holes, the methane flow is solved for a flame at 1850 K](https://raw.githubusercontent.com/thirox-lab/combaero/main/.github/assets/gui_combustor.png)

`combaero-gui` opens in the browser: drag parts onto the canvas, connect them, press **Solve**, click a part for its results. The **Examples** menu holds the worked examples below, and a drawn network saves to a JSON file. More in the [GUI's README](https://github.com/thirox-lab/combaero/blob/main/gui/README.md).

## What is inside

- **Network parts:** pipes with friction and heat transfer (compressible, choking included), orifices and holes, area changes, tees and flow splitters, pressure losses, ejectors, compressors and turbines, combustors with fuel control to a target temperature, vortices, walls.
- **Cooling:** ribs, pin fins, impingement arrays with crossflow, film and effusion cooling, gas radiation, layered walls with temperature-dependent materials.
- **Gas properties:** NASA-9 polynomials from 200 to 6000 K (20 000 K for N2, O2, Ar, CO2, CO and H2), mixture transport properties, humid air.
- **Combustion:** complete, or in partial equilibrium (reforming and water-gas shift, without dissociation), and the inverse problem: the fuel for a temperature.
- **Solver:** one Newton system for the whole network on C++ kernels, each with its analytic derivative, and a second-law check of the answer.

## How far to trust it

We ask two questions of a model and never mix the answers: does the code reproduce its source (*fidelity*), and how well does the model predict somebody else's rig (*accuracy*)? The [validation policy](https://github.com/thirox-lab/combaero/blob/main/docs/VALIDATION_POLICY.md) has the rules. Three worked examples, each a [script](https://github.com/thirox-lab/combaero/tree/main/python/examples/papers) and an entry in the GUI's Examples menu, show what to expect:

| Example | Compared with | Result |
|---|---|---|
| ISO 5167-2 orifice run | the standard's own equations (fidelity) | flow within 0.1 %, permanent loss within 0.01 % |
| Jet array with crossflow, Florschuetz 1981 | the paper's own measured heat transfer by row, 27 points (fidelity) | mean error 13 % |
| C3X cooled turbine vane, Hylton 1983 | measured metal temperatures, about 650 K, models from other sources (accuracy) | mean error 22 to 24 K untuned |

Tuned to one run of the vane, the same model predicts a second run within 10 K on average. That is the intended use for a design study: start from the published models, then tune to your own rig.

Outside the range of its source a correlation goes on smoothly and the result says so, by a flag that names the variable.

## Documentation

| | |
|---|---|
| [Python API](https://github.com/thirox-lab/combaero/blob/main/docs/API_PYTHON.md) | every function, node and element, and what a solve reports |
| [C++ API](https://github.com/thirox-lab/combaero/blob/main/docs/API_CPP.md) | the same kernels from C++ |
| [Examples](https://github.com/thirox-lab/combaero/tree/main/python/examples) | combustors, liners, cycles, nozzles, networks from papers |
| [Units](https://github.com/thirox-lab/combaero/blob/main/docs/UNITS.md) | the unit of every input and output |
| [Building](https://github.com/thirox-lab/combaero/blob/main/docs/BUILDING.md) | from source, and the C++ library alone |
| [Development](https://github.com/thirox-lab/combaero/blob/main/docs/DEVELOPMENT.md) | tests, style, how to contribute |
| [Changelog](https://github.com/thirox-lab/combaero/blob/main/CHANGELOG.md) | what changed in each release |

The version is below 1.0: a minor release may change defaults and results, and the changelog says where.

Found something wrong or missing? [Open an issue](https://github.com/thirox-lab/combaero/issues), best with the network's JSON file or a short script.

## Credits

CombAero, the library and the GUI, is designed and written by [Claude](https://claude.com/claude-code) (Anthropic), with some contributions by Gemini (Google). The maintainer, [thiemom](https://github.com/thiemom), sets the direction, decides on physics and defaults, and approves every change.

The physics belongs to the authors of the papers and handbooks it is taken from. Each model names its source, and the [source register](https://github.com/thirox-lab/combaero/blob/main/validation/sources.yaml) lists them all with what each was used for.

## License

[MIT](https://github.com/thirox-lab/combaero/blob/main/LICENSE)
