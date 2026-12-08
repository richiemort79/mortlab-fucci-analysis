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

## What it does
| Tab | What you get |
|---|---|
| **Intensity traces** | One plot per track: each channel smoothed and normalised 0–1 as in Fucci_Tools, with a strip showing the phase call at every frame. By default each track is fitted to the mean cycle, aligned on its own G1/S, giving smooth curves; the phase calls then come from the fitted curves. A plain running mean is the alternative. Click a plot to enlarge it. |
| **Interpolated cycle** | Each track is resampled to 100 points (% of the track), then the tracks are averaged and the mean rescaled to 0–1, giving a mean ± 95% CI per channel. Arl13b data shows the cilia length; other reporters show the blue channel (histone or p27 markers). Speed through the cycle is optional. Exports the Fucci_Tools *Normalised Interpolated Data* table. |
| **Phase lengths** | Calls each frame red, yellow, green or blue from thresholds on the smoothed red and green channels (as `fucci_call_plot.ijm`), then sums the time in each phase per track. Shows a summary table, a strip plot, the fraction of cells in each phase over time (as in the simulator) and a calls-per-frame raster. The calls can be saved as an MTrackJ file (one track per run of frames with one call, in the call colour) to overlay on the movie in ImageJ, and as a per-frame CSV. |
| **Migration & MSD** | Time-ensemble MSD (Charsooghi et al. 2011, as the lab's `Ensemble_Diffusion_Analysis` macro and R script). MSD is averaged for each time window (the lag: how many frames apart two positions are); the fit starts at a 2-frame window and stops where the MSD first decreases. *D* = slope / 4 with an intercept; α comes from the log–log slope. Also shows pair counts, origin-zeroed tracks coloured by phase, and per-track speed, straightness, *D*, α and Hurst exponent *H* = α/2 (from each track's own time-averaged MSD). |
| **Lineage trees** | One tree per founder against time, each cell coloured frame by frame by its phase call or by its channel mix. Also gives cycle lengths of complete cycles and sister–sister and mother–daughter correlations. |

## Input
The Fucci_Tools results table: one row per cell per frame.

```
 ,Image_ID,Track,Mother?,Frame,X,Y,Ch1_Mean,Ch2_Mean,Ch3_Mean,Ch4_Mean,...
```

- **File types:** comma- or tab-separated (`.csv`, or ImageJ's `.xls`/`.txt`). Extra columns, such as the cilia measurements, are ignored. You can load several files at once.
- **Track names:** a founder `1` divides into `1a` and `1b`. The simulator carries on to `1aa`, `1ab`, and so on. A track's parent is its name minus the last letter.
- **Channels:** the column for each colour is set as in the Fucci_Tools profile. The default, `12304`, is Ch1 cyan, Ch2 green, Ch3 red and Ch4 brightfield.
- **Cilia:** the Fucci_Tools `Length` column (cilia length in pixels) is read and plotted for Arl13b data.
- **Complete cycles:** tracks followed from one division to the next. Where lineages are recorded past the daughters (as in the simulator), that means a track with both a mother and daughters. In a Fucci_Tools table, a daughter counts if Geminin is at its late-cycle peak in its last four frames, because the mitosis click can be a frame early or late.
- **Minimal input:** a Manual Tracking table (`Track, Slice, X, Y`) is enough for the MSD tab.
- **Calibration:** set the time step and pixel size in the left panel. Simulator exports (`FucciSim_<reporter>_<interval>min`) set these, and the reporter, automatically.
- **Reporters:** the same list as the simulator: Fucci(SA)/Fucci2a, H2B-Fucci(SA), Fucci(CA), H1.0-Fucci(CA), Qucci and Arl13b-Fucci2a. Qucci adds a G0 call from the p27K⁻ (cyan) channel, scaled across the whole dataset so only quiescent cells pass its threshold.

Two examples are included in [`examples/`](examples) and load from buttons on the page:
- Arl13b-Fucci2a cells tracked with Fucci_Tools (20 min frames, 0.42 µm/px).
- 72 h of Arl13b-Fucci2a cells from the simulator (20 founders, 388 tracks), with cilia lengths.

Small test sets from each simulator reporter are in [`examples/simulator/`](examples/simulator). Drop one on the page to load it.
Each was exported at 20 min frames with 5% noise and the reporter is set from its file name:

| File | Reporter | Run |
|---|---|---|
| `FucciSim_sa_20min_Results.csv` | Fucci(SA) / Fucci2a | 72 h, 8 founders, 150 tracks |
| `FucciSim_h2bsa_20min_Results.csv` | H2B-Fucci(SA) | 72 h, 8 founders, 160 tracks |
| `FucciSim_ca_20min_Results.csv` | Fucci(CA) | 72 h, 8 founders, 130 tracks |
| `FucciSim_h1ca_20min_Results.csv` | H1.0-Fucci(CA) | 72 h, 8 founders, 140 tracks |
| `FucciSim_qucci_20min_Results.csv` | Qucci | 110 h, 4 founders, 252 tracks; grown to confluence, so cells enter G0 |
| `FucciSim_arl_20min_Results.csv` | Arl13b-Fucci2a | 72 h, 8 founders, 162 tracks, with cilia lengths |

## Links
`?example=tracked` or `?example=sim` loads an example, and `?tab=traces|interp|phases|motion|lineage` opens a tab. For example:
https://richiemort79.github.io/mortlab-fucci-analysis/?example=sim&tab=phases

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
- Riddell J, Noureen SR, Sedda L, *et al.*, Yates CA, Mort RL, Headon DJ (2023). Rapid mechanosensitive migration and dispersal of newly divided mesenchymal cells aid their recruitment into dermal condensates. *PLoS Biol* 21: e3002316. [doi:10.1371/journal.pbio.3002316](https://doi.org/10.1371/journal.pbio.3002316)

## Licence
MIT. See [LICENSE](LICENSE).
