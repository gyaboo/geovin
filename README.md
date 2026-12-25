# Openhole

Well logs, seismic and a 3D reservoir model in one program, for students. It runs in its own window on Windows, or in a desktop browser. Open the files, interpret them, and see the numbers behind every result.

![Well 35/9-7 with its pay intervals in green](preview.png)

## Start it

**Download it.** Get `Openhole-v0.3.0-windows.zip` from [Releases](../../releases/latest), extract it, and open `Openhole.exe`. Windows may warn that the program is not signed: choose More info, then Run anyway. The [user manual](manual/Openhole_Panduan_Pengguna_v1.pdf) (47 pages) is in Indonesian.

**Help test it.** [TESTING.md](TESTING.md) (Indonesian) says what still needs checking, most of all the methods that were never compared with other software.

**Build it yourself.** Run `desktop/build.ps1` once, then open `dist/Openhole/Openhole.exe`. Keep the folder together. It uses WebView2, which is part of Windows 11, and the C# compiler that Windows already has. The three Microsoft files it needs go in `desktop/lib` first: the script says which.

**In a browser.** Open `index.html` in Chrome or Edge, or serve the folder with any static server. It is made for a desktop screen.

Nothing is uploaded. **File** opens files and recent work, and saves in place (`Ctrl+S`) or as a new `.openhole` file. A project keeps your wells, settings, picks and model. The seismic stays in its own SEG-Y file, and Openhole finds it again by itself unless it was moved.

It has three rooms.

| Room | From | To |
|---|---|---|
| **Logs** | LAS files | Shale, porosity, water saturation, net pay, and a report to hand in |
| **Seismic** | SEG-Y, sonic, density, checkshot | Well tie, horizons, faults, depth map, closure, volume in place |
| **3D model** | Well tops, picked horizons, or surfaces and faults from other software | A faulted cell grid with facies, porosity, permeability and Sw, then volumes with P90, P50 and P10 |

Real data to start with: **File > Open Utah FORGE** loads two wells and a small 3D seismic cube of a geothermal test site. There is no oil in it, so use it for the well tie, the granite horizon and the map.

No oil field at hand? Seismic > Practice makes a field from a number: a dome, faults, three wells and a hidden answer. Interpret it, then have it marked. The same number gives the same field, so friends can compete.

![Reservoir top tracked through a practice field, with the synthetics of two wells](preview-section.png)

![Structure map of the same horizon](preview-map.png)

![3D model of the practice field](preview-model.png)

## From logs to pay

1. **File, then Open files** (or Ctrl+O, or drag them in). Choose everything at once: LAS, Excel, CSV or text. Zone tops, core, deviation surveys and checkshots are recognised by their columns and go to the well they name.
2. **Shale.** Drag the clean and shale lines on the GR histogram.
3. **Porosity.** Pick the rock and the logs. Check it on the density and neutron crossplot.
4. **Water.** Drag down the log over a zone that holds only water, and Rw is read from it on the Pickett plot.
5. **Pay.** Set the three cutoffs. The pay intervals and zone totals follow.

Every page has a "Worked at" box that puts the numbers of one depth into the formula, so a result can be checked by hand.

## From seismic to volume

1. **Well tie.** Sonic and density make a synthetic trace. Slide it, or add tie points, until it matches the seismic at the well.
2. **Section.** Start a horizon from a well top, track it in 3D, and draw faults as sticks.
3. **Map.** Grid the horizon, turn time into depth so it fits the wells, find the closure, and work out the volume.
4. **3D model.** Build the reservoir, see the next part.

SEG-Y files are read piece by piece, so a 1.3 GB volume opens in a second or two. Inline and crossline bytes are found by themselves.

## The reservoir model, step by step

The pages of the 3D model room follow the usual order of a static model.

1. **Structure.** Choose the zones. Each top can come from the wells, from a horizon you picked, or from a depth surface file. Faults shift the cells, and a diagram shows where reservoir touches reservoir across a fault.
2. **Blocked wells.** Every cell a well passes through gets the average of its logs. Check that the averages still match.
3. **Variogram.** How fast the rock changes. Up and down is measured from the logs. Sideways is measured only when there are enough wells, else it is an assumption and the page says so.
4. **Facies.** Sand and shale, or your own log facies, by indicator simulation (SIS) or indicator kriging.
5. **Porosity.** Layer averages, kriging or Gaussian simulation (SGS), inside each facies. Permeability follows from a line against porosity.
6. **Saturation.** One contact for the field or one for each area (suggested from where the wells show oil and water), then Sw from the logs, from height above the contact (Leverett J), or one number.
7. **Volumes.** By zone, facies or fault block, with one cell worked out by hand. Only the pool joined to a well with pay is counted, and it warns when the pool runs off the model. Try a new well anywhere.
8. **Range.** Many versions with other seeds, contacts, porosity and volume factors, and which of them matters most.
9. **Export.** GRDECL for Petrel and tNavigator, CSV and pictures.

Surfaces are read as IRAP classic or ZMAP+ grids. Fault sticks are X, Y, Z points with a line of 999 between sticks. A `.dev` file brings the position and kelly bushing of its well. Feet or metres, and up or down, are found by comparing with the well tops, and you can change them.

## What it does

| Part | Methods |
|---|---|
| Shale volume | Linear, Larionov (young and older rock), Clavier, Steiber |
| Porosity | Density and neutron (mean or gas), density, neutron, sonic (Wyllie, Raymer), all corrected for shale |
| Water saturation | Archie, Simandoux, Indonesia |
| Rw | Water zone on a Pickett plot, salinity and temperature, or typed |
| Permeability | Timur, Tixier, or a fit to core |
| Core | Log against core, and flow units from RQI and FZI (Amaefule 1993) |
| Logs | Zoom, editable tracks, log calculator, settings per zone, wells side by side |
| Data check | Spikes, gaps, flat parts, bad hole and odd units, each with what to do |
| Depth | Shift one curve against another, true vertical depth, two-way time |
| Facies and statistics | Groups of similar log readings, tables, histograms and correlations |
| Confidence | Net pay run many times with uncertain settings: P90, P50, P10 and what matters most |
| Report | A4 with results, settings, equations, a worked example and the log at true scale |
| Well tie | Ricker or statistical wavelet, checkshot drift, shift, stretch, polarity, chance check |
| Horizons and faults | Snapping, tracking along a line or in 3D, variance and RMS slices, flattening |
| Maps | Time, depth, thickness, amplitude, dip, closure and spill point, volume in place |
| 3D model | Faulted grid, variogram, SIS and SGS, indicator and simple kriging, J function, upscaling check, cuts and filters |
| Seismic and model files | Horizon and fault text, XYZ, ZMAP+, GRDECL, CSV, PNG |
| Saving | Project (.openhole), pay table (CSV), results (LAS), picture (PNG) |

Zoom with the buttons, the slider, Ctrl and scroll, or the keys `+`, `-` and `0`. Drag on the depth column to zoom to an interval. `Backspace` goes to the last view and `Ctrl+Z` undoes.

## How it was checked

The engine was compared with LithoQuant 2.2.0 on well 121-1, using the numbers printed in a training guide (HAGI and LithoQuant, 2026).

| | Guide | Openhole |
|---|---|---|
| Rw from the water zone | 0.1423 ohm.m | 0.1423 ohm.m |
| Net reservoir | 723.25 ft | 723.25 ft |
| Net pay | 306.50 ft | 306.50 ft |
| Porosity and Sw in pay | 0.177 and 0.142 | 0.177 and 0.142 |
| Core against log porosity | R² 0.82 | R² 0.82 |

This covers one well and one route: linear shale, density and neutron, Archie. The other methods are checked against their equations in `tests/`, not against other software.

The seismic part was checked on a practice field, where the truth is known: field 1, level 1. The well tie of MADEUP-3 gave r = 0.97 at a shift of 1 ms. The reservoir top, tracked by itself from the wells, had an RMS error of 0.4 ms. That is an easy field with little noise. On two harder fields, net pay was within 0.1 m of the truth in every well, and oil in place came out 3% and 7% too low. Real data is harder still, and tracked horizons need to be looked at line by line.

The 3D model was checked on a practice gas field (field 1, level 2) with the true top and faults given, and three wells. Gas in place was 23.1 billion scf with layer averages against 21.9 in the truth, 5% too high. With the same top and faults read from files it was 22.3, 1% too high. This tests the grid and the sums, not the picking. With cells of 100 m instead of 50 m, 36% of the net rock was lost in the narrow block between the faults, so keep at least four cells between two faults. The simulations were tested against their own input (histogram, variogram, facies shares), not against GSLIB or Petrel.

The training files are not included because they are not ours to share.

```
node --test "tests/*.test.js"
```

## Limits

- It starts with guesses: GR limits from percentiles, the rock from the photoelectric curve when there is one, and Rw from the low end of apparent Rw. The page says so until you set Rw yourself.
- The neutron log is taken to be in limestone units. The shift for sandstone and dolomite is one constant, not a tool chart.
- No environmental, invasion or gas correction beyond the simple gas average.
- Depths are used as logged. Thickness is not corrected for a deviated well.
- Wells are drawn as vertical on seismic and in the model. Seismic time 0 is sea level unless you type another datum on the Well tie page.
- Faults in the model stand upright and follow cell edges in steps. Reverse faults that repeat a layer are not possible.
- Porosity and facies are filled as if the faults were not there.
- It is a static model. Openhole does not simulate flow.
- GRDECL and ZMAP+ files were read back by a program, not yet opened in Petrel or tNavigator.
- Bo, Bg and the variogram are typed assumptions. Between a few wells, a 3D model is an idea and not a measurement.
- Saving in place and recent files need the Windows program, Chrome or Edge. Other browsers download a copy instead.
- It is a learning tool. Check important results in other software.

## Code

`js/petro.js` is the petrophysics, `js/las.js`, `js/import.js` and `js/segy.js` read files, `js/surfaces.js` reads depth surfaces and fault sticks, `js/model3d.js`, `js/geostat.js` and `js/reservoir.js` are the 3D model, `js/draw.js` draws logs, `js/app.js` is the page, and every page of the menu has its own file in `js/pages/`. The page has no dependencies. `desktop/` holds the Windows window around it. After changing the example wells, run `node tools/build_examples.js`.

Code: MIT. Example wells: FORCE 2020, CC BY 4.0. Utah FORGE wells and seismic, CC BY 4.0. See [DATA_LICENSE.md](DATA_LICENSE.md). Openhole is not connected to LithoQuant, HAGI, Petrel or tNavigator.
