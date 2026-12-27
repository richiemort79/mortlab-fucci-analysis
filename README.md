# Fucci track analysis

**[▶ Open the analysis page](https://richiemort79.github.io/mortlab-fucci-analysis/)**: it runs in your browser, with nothing to install. Your files are read locally and never uploaded.

A web version of the plotting tools in [Fucci_Tools](https://github.com/richiemort79/fucci_tools), with migration and lineage
analysis added. Load the results table you get from tracking Fucci cells in ImageJ, or tracks exported from the
[Fucci simulator](https://richiemort79.github.io/mortlab-fucci-sim/). From that one table you get:
- normalised intensity traces
- the interpolated mean cell cycle
- phase lengths
- MSD and diffusion coefficients
- origin-zeroed track plots
- lineage trees

Every plot can be saved as SVG or PNG, and every table as CSV.

Built by [The Mort Lab](https://wp.lancs.ac.uk/mortlab/) at Lancaster University.

![The interpolated cell cycle of 15 tracked Arl13b-Fucci2a cells: hCdt1 (red), hGem (green) and cilia length (dashed)](docs/screenshot.png)

> **Research software: use at your own risk.** Read *About the analysis* on the page for the methods and their limits, and check the phase calls against your movies before relying on the results.

## What it does
| Tab | What you get |
|---|---|
| **Intensity traces** | One plot per track: each channel smoothed and normalised 0–1 (per track as in Fucci_Tools, or on a scale shared by the dataset or movie), with a strip showing the phase call at every frame. By default each track is fitted to the mean cycle, aligned on its own G1/S, giving smooth curves; the phase calls then come from the fitted curves. Cells the mean cycle describes poorly (R² < 0.6) are marked and keep their own smoothed data. Blue and far-red markers are not fitted: every track is smoothed in the same way over 1 h. A plain running mean is the alternative. The x axis runs 0–100% of the track (of the cycle, for a complete one), or in hours on one scale for all cells. Click a plot to enlarge it. |
| **Interpolated cycle** | Each track is resampled to 100 points (% of the track), then the tracks are averaged and the mean rescaled to 0–1, giving a mean ± 95% CI per channel. Arl13b data shows the cilia length; other reporters show the blue channel (histone or p27 markers). Speed through the cycle is optional. Exports the Fucci_Tools *Normalised Interpolated Data* table. |
| **Phase lengths** | Calls each frame red, yellow, green or blue from thresholds on the smoothed red and green channels, then sums the time in each phase per track. Shows a box plot with every cell as a point (in hours or as % of the cycle; the phases are those of the chosen reporter, with the G1, S/G2/M and whole-cycle totals set apart), a summary table, the fraction of cells in each phase over time (as in the simulator) and a calls-per-frame raster. The calls can be saved as an MTrackJ file (one track per run of frames with one call, in the call colour) to overlay on the movie in ImageJ, and as a per-frame CSV. |
| **Migration & MSD** | Time-ensemble MSD (Charsooghi et al. 2011). MSD is averaged for each time window (the lag: how many frames apart two positions are); the fit starts at a 2-frame window and stops where the MSD first decreases. *D* = slope / 4 with an intercept; α comes from the log–log slope. Also shows pair counts, origin-zeroed tracks coloured by phase, and per-track accumulated and Euclidean distance, speed, persistence (Euclidean / accumulated), *D*, α and Hurst exponent *H* = α/2 (from each track's own time-averaged MSD). |
| **Lineage trees** | One tree per founder against time, each cell coloured frame by frame by its phase call or by its channel mix. Also gives cycle lengths of complete cycles and sister–sister and mother–daughter correlations. |

## Input
The Fucci_Tools results table: one row per cell per frame.

```
 ,Image_ID,Track,Mother?,Frame,X,Y,Ch1_Mean,Ch2_Mean,Ch3_Mean,Ch4_Mean,...
```

- **File types:** comma- or tab-separated (`.csv`, or ImageJ's `.xls`/`.txt`). Extra columns, such as the cilia measurements, are ignored. You can load several files at once.
- **Track names:** a founder `1` divides into `1a` and `1b`. The simulator carries on to `1aa`, `1ab`, and so on. A track's parent is its name minus the last letter.
- **Channels:** the column for each colour is set as in the Fucci_Tools profile. The default, `12304`, is Ch1 cyan, Ch2 green, Ch3 red and Ch4 brightfield.
- **Cilia:** the Fucci_Tools `Length` column (cilia length in pixels) is read and plotted for Arl13b data. Each cell gets its own smooth curve, which steps from 0 to the mean of the first three lengths, is scaled to the cell's plateau length, and stops at the last measured frame, because a cilium can be lost between two frames.
- **Complete cycles:** tracks followed from one division to the next. Where lineages are recorded past the daughters (as in the simulator), that means a track with both a mother and daughters. In a Fucci_Tools table, a daughter counts if Geminin is at its late-cycle peak in its last four frames, because the mitosis click can be a frame early or late.
- **Minimal input:** a Manual Tracking table (`Track, Slice, X, Y`) is enough for the MSD tab.
- **Calibration:** set the time step and pixel size in the left panel. Simulator exports (`FucciSim_<reporter>_<interval>min`) set these, and the reporter, automatically.
- **Reporters:** the same list as the simulator: Fucci(SA)/Fucci2a, H2B-Fucci(SA), Fucci(CA), H1.0-Fucci(CA), Qucci and Arl13b-Fucci2a. Qucci adds a G0 call from the p27K⁻ (cyan) channel, scaled across the whole dataset so only quiescent cells pass its threshold.

Example data are included in [`examples/`](examples) and load from the **Example data** menu on the page, which also sets the reporter:
- Arl13b-Fucci2a cells tracked with Fucci_Tools (5 movies, 20 min frames, 0.42 µm/px).
- Chick DF1 fibroblasts with H2B-Fucci2a, called H2B-Fucci(SA)2 in the paper (Sudderick et al., 2026): 28 tracks, 16 complete cycles, 3 movies, 10 min frames, 48 h.
- The same cell line with H1.0-Fucci(CA), called H1.0-Fucci(CA)2 in the paper: 32 tracks, 15 complete cycles, 3 movies, 10 min frames, 48 h.
- Chick limb bud micromass culture with H1.0-Fucci(CA) (Sudderick et al., 2026): 12 tracks, 6 complete cycles, 2 movies, 10 min frames.
- A small simulator export for each reporter, in [`examples/simulator/`](examples/simulator).

The three chick tables are selections from the original tracking tables, made by [`tools/curate_chick.py`](tools/curate_chick.py), which lists every correction and rule. No measurement was altered. Cells were left out if the mean cycle fits their red or green poorly (R² < 0.6) or if the track jumps more than 60 pixels between frames, along with their descendants. Whole families were then drawn at random until there were at least 15 complete cycles, as in the Arl13b set; for the micromass only 6 passed, and all are included. They are clean examples for trying the page, not a fair sample: do not use them to estimate averages or variability. The DF1 pixel size (0.67 µm) was measured by lining the tracks up with the nuclei in the paper's S1 and S2 Videos, which carry a 50 µm scale bar; both gave 0.670 µm. The micromass movies could not be matched to a video, so they are assumed to have the same pixel size, and their speeds and distances are provisional.

The simulated sets were exported at 20 min frames with 5% noise; the reporter is set from the file name:

| File | Reporter | Run |
|---|---|---|
| `FucciSim_sa_20min_Results.csv` | Fucci(SA) / Fucci2a | 72 h, 4 founders, 82 tracks |
| `FucciSim_h2bsa_20min_Results.csv` | H2B-Fucci(SA) | 72 h, 4 founders, 60 tracks |
| `FucciSim_ca_20min_Results.csv` | Fucci(CA) | 72 h, 4 founders, 60 tracks |
| `FucciSim_h1ca_20min_Results.csv` | H1.0-Fucci(CA) | 72 h, 4 founders, 82 tracks |
| `FucciSim_qucci_20min_Results.csv` | Qucci | 110 h, 2 founders, 106 tracks; grown to confluence, so cells enter G0 |
| `FucciSim_arl_20min_Results.csv` | Arl13b-Fucci2a | 72 h, 4 founders, 78 tracks, with cilia lengths |

## Normalisation
Two settings under **Processing** control how intensities are scaled before the traces are drawn and the phases called.

**Normalise 0–1** sets the scale:

| Setting | Scale | Use it for |
|---|---|---|
| **Each track** (default) | The track's own minimum to maximum | Complete cycles |
| **Whole dataset** | 1st–99th percentile of each channel over every loaded track | Mixed populations: arrested, non-cycling or partly tracked cells |
| **Each movie** | The same, within each `Image_ID` | Movies that differ in brightness but have a similar mix of cells |
| **Off (raw)** | None; phase calls still use the per-track scale | Looking at the measured intensities |

On the dataset and movie scales the red and green thresholds are fractions of the shared range, so check the calls against the movie (**Download MTrackJ overlay**) and adjust them if needed.

**Divide red and green by** corrects for differences in labelling, using a marker present in every nucleus in the cyan or far-red channel. The background you enter (the intensity where there are no cells) is subtracted from both channels first. The **Reference value** is either:
- **Track median** (default): one value per cell. Corrects differences between cells without changing the shape of their curves, so with **Each track** it only matters for channels that hardly change, which are always put on the dataset scale.
- **Each time point**: red ÷ reference in the same frame. Also corrects shared changes over time such as focus, but only suits a marker that is constant through the cycle.

Histone markers may not be constant: H2B and H1.0 roughly double through the cycle in the simulator. Cyan cannot be the reference for Qucci (p27K⁻) or Arl13b-Fucci2a (the cilium).

As a guide to what to expect, tracks from the example data were cut to 8 h pieces and their phase calls (running mean) compared with those of the full tracks:

| Example | Each track | Whole dataset | Each movie |
|---|---|---|---|
| Fucci(SA), simulated | 89% | 95% | 95% |
| H2B-Fucci(SA), simulated | 87% | 95% | 95% |
| Arl13b-Fucci2a, tracked cells | 80% | 88% | 91% |

## Links
`?example=tracked`, `df1_2a`, `df1_ca` or `micromass` for the real cells, or a reporter (`sa`, `h2bsa`, `ca`, `h1ca`, `qucci`, `arl`) for the simulated sets, loads an example, and `?tab=traces|interp|phases|motion|lineage` opens a tab. For example:
https://richiemort79.github.io/mortlab-fucci-analysis/?example=qucci&tab=phases

## Running it locally
It is a static page (`index.html`, `app.js`, `style.css`) with no build step and no dependencies. Serve the folder, for example
with `python3 -m http.server`, and open http://localhost:8000. If you open `index.html` straight from disk, loading your own
files still works, but some browsers block the example buttons.

## Citing
If you use this in published work, please cite the method papers below and link to this repository. Bugs and suggestions:
[GitHub issues](https://github.com/richiemort79/mortlab-fucci-analysis/issues).

## References
- Charsooghi MA, Akhlaghi EA, Tavaddod S, Khalesifard HR (2011). A MATLAB program to calculate translational and rotational diffusion coefficients of a single particle. *Comput Phys Commun* 182: 400–408. [doi:10.1016/j.cpc.2010.09.017](https://doi.org/10.1016/j.cpc.2010.09.017)
- Ford MJ, Yeyati PL, Mali GR, *et al.*, Mill P, Mort RL (2018). A cell/cilia cycle biosensor for single-cell kinetics reveals persistence of cilia after G1/S transition is a general property in cells and mice. *Dev Cell* 47: 509–523. [doi:10.1016/j.devcel.2018.10.027](https://doi.org/10.1016/j.devcel.2018.10.027)
- Mort RL, Ford MJ, Sakaue-Sawano A, *et al.*, Miyawaki A, Jackson IJ (2014). Fucci2a: a bicistronic cell cycle reporter that allows Cre mediated tissue specific expression in mice. *Cell Cycle* 13: 2681–2696. [doi:10.4161/15384101.2015.945381](https://doi.org/10.4161/15384101.2015.945381)
- Riddell J, Noureen SR, Sedda L, *et al.*, Yates CA, Mort RL, Headon DJ (2023). Rapid mechanosensitive migration and dispersal of newly divided mesenchymal cells aid their recruitment into dermal condensates. *PLoS Biol* 21: e3002316. [doi:10.1371/journal.pbio.3002316](https://doi.org/10.1371/journal.pbio.3002316)
- Sudderick ZR, Briggs T, Mubarak S, *et al.* (2026). FuChi is a cell cycle biosensor for tracking cell cycle dynamics during avian development. *PLoS Biol* 24(10): e3004036. [doi:10.1371/journal.pbio.3004036](https://doi.org/10.1371/journal.pbio.3004036)
- Van Kerckvoorde M, Ford MJ, Yeyati PL, Mill P, Mort RL (2021). Live imaging and analysis of cilia and cell cycle dynamics with the Arl13bCerulean-Fucci2a biosensor and Fucci Tools. *Methods Mol Biol* 2329: 291–309. [doi:10.1007/978-1-0716-1538-6_21](https://doi.org/10.1007/978-1-0716-1538-6_21)

## Licence
MIT. See [LICENSE](LICENSE).
