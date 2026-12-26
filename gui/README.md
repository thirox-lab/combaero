# CombAero Network Designer GUI

**Interactive design and diagnostic environment for fluid-thermal networks.**

The CombAero GUI allows for rapid construction of complex aerospace networks using a drag-and-drop interface powered by React Flow and a high-performance C++ backend.

## Quick Start

### 1. Install

Create a virtual environment (Python 3.12+; we recommend [uv](https://docs.astral.sh/uv/)) and install:

```bash
uv pip install combaero-gui
```

### 2. Launch

```bash
combaero-gui
```

Open http://127.0.0.1:8000 in your browser.

## Key Workflows

- **Build**: Drag nodes (Plenums, Boundaries) and elements (Orifices, Channels) from the sidebar.
- **Connect**: Click and drag from node handles to element ports.
- **Undo**: The arrows in the header (or `Ctrl+Z` / `Cmd+Z`, redo with `Shift`) step through the edits, a Clear or a Load included, and bring back the solution that belonged to each network.
- **Edit several at once**: Select more items with `Ctrl`/`Cmd`+click, or a box with `Shift`+drag. An edit in the Inspector changes every selected item of the kind shown.
- **Solve**: Click **Solve Network** in the header (or press `Ctrl+Enter` / `Cmd+Enter`). Successful solves turn element borders green; failed or refused solves are marked dashed red with the solver message in the status badge.
- **Sweep**: Click **Sweep** in the header to solve the network over a range of one input and plot any result; the network drawn stays as it is.
- **Save / Load**: Use **Save** and **Load** in the left sidebar's Project section to write or open network JSON files.
- **Inspect**: Click on any node or element to view real-time diagnostics in the Inspector sidebar.
- **Export**: **Export CSV** writes the results, one row per entity with units in the headers, and the inputs that defined the case. `gui.backend.results.load_results(path)` reads it back into a one-row-per-case table (format: `docs/GUI_TECHNICAL.md`, "CSV Export").
- **Examples**: The **Examples** menu in the header opens worked examples rebuilt from papers (the Florschuetz 1981 jet array, an ISO 5167-2 orifice metering run, the Hylton 1983 C3X cooled vane). Each opens with a short description: the source, what is reproduced, where to look, and whether the comparison is fidelity (the source's own data), cross-source, or tuned (tuners fitted to the source's data, the untuned error reported beside it). The matching scripts, with the full comparison, are in `python/examples/papers/` of the source repository.

---

## Programmatic & Headless Use

To build, modify, or solve networks from Python without driving the browser UI, use `gui.backend.runner.NetworkRunner` (see `docs/GUI_TECHNICAL.md`) or save a network JSON file and open it via the **Load** button in the sidebar.

---

## Related

- **[combaero](https://pypi.org/project/combaero/)** — the C++ physics core and Python API powering this GUI.
- **[Source & docs](https://github.com/thirox-lab/combaero)** — monorepo with full API reference and technical documentation.

## Credits

Designed and written by [Claude](https://claude.com/claude-code) (Anthropic), with some contributions by Gemini (Google), under the direction of [thiemom](https://github.com/thiemom). See the [main README](https://github.com/thirox-lab/combaero#credits).
