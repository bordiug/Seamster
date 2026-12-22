# Seamster

Seamster paints a 3D model into color areas for multicolor printing (Bambu Studio, AMS). It finds the borders between colors along the model's cavities: creases, seams and gaps between parts. It is a single HTML file that runs in the browser. Your model is never uploaded: everything is computed on your computer.

**Online:** https://bordiug.github.io/Seamster/ (if GitHub Pages is enabled for this repository). You can also download `index.html` and open it in Chrome. An internet connection is needed either way, because the Three.js and fflate libraries load from a CDN.

Status: prototype. The end of this page lists what has and has not been tested.

---

## Quick start

1. **Open…** and pick an STL, OBJ or 3MF file, or drop the file onto the window.
2. Pick a color with keys **1–6** and click the model. This places a **seed**: the color grows from it and stops at cavities.
3. Place a seed of another color on another part. The model splits along the cavity between them.
4. **Bambu template…** and pick any `.3mf` saved by Bambu Studio that has at least as many filaments as you use colors. You do this once, the browser remembers it.
5. **Export 3MF** and open the file in Bambu Studio. Color 1 prints with the filament in slot 1, color 2 with slot 2, and so on.

---

## Interface

### Left panel

Click a section title to collapse it. Hover over a button or slider to see what it does. The ↺ button next to a slider, or a double-click on the slider, restores its default value.

| Section | What it does |
|---|---|
| **Model** | Open a model (STL, OBJ, 3MF) or a `.seamster` session. **Reload** discards all work and reads the model again (from disk in Chrome, if it was opened with the Open button). **Save session** stores all work in one file. |
| **Colors** | Buttons 1–6 pick the active color. **Edit**, or a double-click on a button, changes it (remembered in the browser). **Reset** restores the defaults. These are screen colors only: the real filament is set in Bambu Studio by slot number. |
| **Painting** | The Seeds and Cut tools, edge strength, smoothing and freezing. |
| **Cavity detection** | How cavities are found. You rarely need to change it. |
| **Export** | Share of each color, modifiers, file name, Bambu template, export buttons. |

### Viewport

- **View** (top left)
  - **Colors**: the painted model.
  - **Heatmap**: where the program sees cavities.
  - **Plain**: the model without colors.
  - **Layers**: stripes by height above the build plate (0.2 mm by default).
  - **Overhangs**: surfaces steeper than the set angle, in red.
  - **Wireframe**, **seeds** and **color borders** can be switched on and off.
- **Model rotation** (top right): degrees around X, Y and Z. The grid shows the build plate. Sliders snap softly to every 15°. The mouse wheel over a slider turns by 1°, or to the next 15° with Shift. The rotation is written into the export.
- **View gizmo** (bottom right): click a dot to look from that side. The dots between the axes give 45° views.
- **Shortcuts** (bottom left): list of keyboard shortcuts.
- **Model info**: press **I** for triangle count, size, mesh check and color shares.

### Camera

Left button orbits, right button pans, wheel zooms, **R** resets the view.

---

## Painting

### Seeds (S)

- **Click** places a seed of the active color.
- **Shift+click** removes the nearest seed.
- **Brush (B)**: hold the left button and drag to place a line of seeds. To orbit in this mode, use the right button, or hold **Space** with the left button.
- **Z** or Cmd/Ctrl+Z undoes the last seed or the whole stroke. It also brings seeds back after **Clear**.

Tip: place seeds in the middle of an area, not at its edge. If a color leaks through a gap in a cavity, brush along the border with the other color, or use a cut.

**Edge strength** sets how firmly colors stop at cavities. Set it once per model. Changing it later can shift finished parts, so freeze them first.

**Smoothing** removes spikes and hooks of one or two triangles on color borders (0 = off). It can swallow very thin details.

### Cut (L)

Use a cut where the cavity is weak or missing.

1. Click points along the line you want. The path between them snaps to the cavity.
2. Close the loop: click the first point (it turns green) or press **Enter**. **Esc** finishes an open line. When you go around a thin part such as a tail, place at least 3–4 points around it.
3. The yellow line works as a wall. Switch to Seeds (S) and click each part.

Settings:

- **Path pull**: how strongly the path is drawn into cavities. Change it while drawing with **Shift+wheel** or **[ ]**.
- **Straightness**: for cuts across flat surfaces. Use Path pull 0 and Straightness 1–3.
- **Point snap**: a click moves to the deepest cavity within this many screen pixels. 0 = exactly where you clicked.
- **Eraser**: **Shift+click** erases the piece of line within this radius, **Alt+Shift+click** erases the whole section. **Z** undoes it. Redraw the gap with the Cut tool: ends snap to finished lines.

### Protecting finished parts

A frozen color shows ❄ on its button.

- **❄ Color (C)** freezes the active color: seeds, the brush and Edge strength no longer change it. **❄ All** freezes everything painted.
- **☀ Color (U)** unfreezes the active color, **☀ All (Shift+U)** unfreezes everything. A part without seeds gets one in its middle, so its color does not disappear. **Z** undoes freezing and unfreezing, as long as no seeds were added after it.
- **Seams → lines (F)** turns color borders into yellow cut lines that you can erase or extend.

---

## Mesh check

After loading, the program checks that the model is watertight: no open edges (holes), no non-manifold edges (shared by three or more faces) and no flipped faces. If it finds a problem, a large red warning appears and the problem edges are drawn in red. Repair the model in Bambu Studio, save it and open it again before you paint.

## Opening a painted 3MF

Colors from a 3MF painted in Seamster or Bambu Studio are loaded frozen.

- Only whole triangles are read, for filaments 1–6. Triangles split by the slicer's brush, or painted with filament 7 and above, are skipped. A message tells you how many, and you can paint them with seeds.
- Unpainted triangles get the color of the filament assigned to their part.
- Modifier and negative parts are not loaded. Tick **modifier** again where you need it.

## Sessions

**Save session** writes a `.seamster` file with the model, seeds, cut lines, freezes, rotation, colors, modifier choices, Bambu template and slider values. Open it with the normal **Open…** button. Nothing is saved automatically: closing the tab loses unsaved work.

## Export to Bambu Studio

1. **Template.** Without it Bambu Studio reports "3mf generated by an old version, loading geometry data only" and can drop the colors. The template needs at least as many filaments as you use colors, otherwise Bambu shows the extra colors as filament 1. The easiest way is to save one Bambu Studio project with a simple cube and 6 filaments, and pick it here.
2. **Placement.** The model is centered on the build plate (128×128 mm without a template) with its lowest point at z = 0. A warning appears if it does not fit.
3. **Colors.** Color N goes to filament slot N. The field on the right is the raw `paint_color` code.
4. **Modifiers.** Tick **modifier** for a color to add a simplified closed volume around its area (`modifier_part`). It is shown translucent in the viewport. In Bambu Studio you can give it its own settings, such as walls or fuzzy skin.
5. **File name.** Chrome shows a save dialog, other browsers download the file.

**OBJ** exports the model with one face group per color.

---

## Keyboard shortcuts

Shortcuts also work with a non-Latin keyboard layout.

| Key | Action |
|---|---|
| 1–6 | Pick a color |
| S / L | Seeds / Cut |
| B | Brush (Seeds mode) |
| Z, Cmd/Ctrl+Z | Undo |
| Shift+click | Remove a seed / erase a piece of a cut line |
| Alt+Shift+click | Erase a whole line section |
| Space+drag | Orbit while brushing |
| Enter / Esc | Close / finish the cut line |
| [ ] or Shift+wheel | Path pull while cutting |
| C / U | Freeze / unfreeze the active color |
| Shift+U | Unfreeze everything |
| F | Seams → lines |
| W / V | Wireframe / seeds |
| H | Colors / heatmap |
| I | Model info |
| R | Reset camera |
| ? | Show shortcuts |

---

## Requirements and limits

- Chrome is recommended. The save dialog and re-reading a file from disk need Chrome or Edge.
- The largest model tested has 500,000 triangles. Larger models work more slowly.
- Up to 6 colors.
- All objects in a 3MF are merged into one model.

## Test status

Tested:

- The structure of exported 3MF files, with scripts.
- The program in headless Chrome.
- Exported files with a Bambu template open in Bambu Studio 2.9.2 with colors and modifiers.
- Paint codes match the table in the Bambu Studio source code.

Not tested automatically:

- Chrome's real file dialogs.
- 3MF files from other slicers.

## Development

- `src/core.js`: algorithms without DOM (weld, topology, cavity metrics, BVH, segmentation, cutting, decimation, modifiers).
- `src/template.html`: interface.
- `python3 src/build.py` inserts the core into the template and writes `index.html`.
