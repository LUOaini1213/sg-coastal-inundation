# sg-coastal-inundation

Screening-level coastal flood exposure for Singapore under extreme sea levels and IPCC AR6
sea-level rise: tide-gauge extreme value analysis, AR6 projections, a hydraulically connected
"bathtub" on an open 30 m DEM, a 2-D local-inertial storm-tide model for one sub-domain, and
exposure of buildings, roads, MRT stations and residents, published as an interactive map.

**Live map:** https://luoaini1213.github.io/sg-coastal-inundation/ ·
**Technical report:** [report/report.pdf](report/report.pdf)

> **Not an official flood map.** Independent personal project by Wenjie Luo; not affiliated with,
> reviewed or endorsed by PUB or any other agency, university or institute. It ignores coastal defences, drainage,
> waves and rainfall, and runs on a global surface model with metre-level vertical error. Nothing here was
> compared with an observed flood, and part of the mapped area already lies below an ordinary high tide. Use
> it to understand the method and the sensitivities, not to judge any site.

![Flood map](outputs/figures/flood_map.png)

## Headline results

| 100-year still-water event | Water level (m above MSL 1995–2014) | Flooded land (km²) [AR6 likely range] | of which mainland (km²) | Buildings within ~60 m | Residents (proxy) | Roads (km) | MRT stations |
|---|---|---|---|---|---|---|---|
| 2020 sea level | 1.94 | 7.9 | 3.1 | 941 | 2,500 | 69 | 1 |
| SSP2-4.5, 2050 | 2.09 | 8.5 [8.1–9.0] | 3.4 | 1,045 | 2,720 | 76 | 1 |
| SSP1-2.6, 2100 | 2.32 | 10.0 [8.7–12.6] | 4.4 | 1,264 | 3,020 | 93 | 1 |
| SSP2-4.5, 2100 | 2.44 | 11.3 [9.3–14.1] | 5.2 | 1,344 | 3,130 | 104 | 1 |
| SSP5-8.5, 2100 | 2.66 | 13.7 [11.4–18.3] | 6.5 | 1,558 | 3,460 | 134 | 3 |

All 14 scenarios (10- and 100-year events × 2020 / 3 SSPs × 2050 / 2100) are in
[outputs/exposure_scenarios.csv](outputs/exposure_scenarios.csv) and per planning area in
[outputs/exposure_by_planning_area.csv](outputs/exposure_by_planning_area.csv).

What the numbers say, plainly:

* **About half of the flooded area is on offshore islands and recent reclamation**, not on the
  populated mainland: for the 100-yr SSP5-8.5 2100 case 53% of the flooded area is in
  the three island planning areas, and the largest planning-area totals are North-Eastern Islands (3.7 km²), Western Islands (3.2 km²), Queenstown (1.6 km²).
  Residents near flooded cells number in the low thousands; raised reclamation platforms
  along the mainland coast probably explain part of that, and the DSM's upward bias another part.
* **Part of the mapped area cannot be storm flooding of normal dry land.** 3.1 km² already lies below the
  median daily high tide (1.01 m): 39% of the 2020 area and 23% of the 2100 SSP5-8.5 area. The
  gauge has also passed the 2020 10-year level (1.765 m, 6.7 km² on the map) on two occasions
  (1.92 m on 1999-12-23, 1.82 m on 2023-01-25). Cells this low are DEM error, ground still under
  construction when the DEM was acquired, intertidal ground, or land behind defences. No result here was
  compared with an observed flood.
* **Hydraulic connectivity matters:** a naive "everything below the water level" bathtub gives
  36.3 km² for the same case, 2.6× the connected result.
* **Three vertical uncertainties are of similar size.** For the 2100 SSP5-8.5 100-yr area, the AR6 likely range
  (in the table) spans 11.4–18.3 km², the 95 % interval of the 100-yr level (not in the table)
  11.7–17.3 km², and a ±0.3 m shift of the DEM-to-MSL offset 10.6–18.1 km². The ±0.3 m is an
  assumed step, not an estimated error. Ignoring the offset altogether (treating the EGM2008 geoid as
  mean sea level) gives 5.6 km².
* **Event duration matters little at the modelled site:** in the 2-D sub-domain a realistic
  72-hour storm-tide hydrograph floods 98% of the bathtub extent. The site is mostly a container terminal,
  part of it still being reclaimed when the DEM was acquired, so this tests the method, not the place (see §4).

## Method

### 1. Extreme sea levels — Tanjong Pagar tide gauge

* UHSLC research-quality hourly record, station 699 (Tanjong Pagar, GLOSS 044),
  338,246 valid hours, 1984–2023, metres above the gauge's chart datum.
* **Datum:** everything is referenced to the 1995–2014 mean sea level (the AR6 baseline),
  which is 1.71 m above the gauge chart datum (mean of the annual means of years with
  ≥80 % data). No benchmark or Singapore Height Datum conversion is used or needed for the
  extremes.
* **Detrending:** a linear trend fitted to the annual means (3.1 ± 0.5 mm/yr, OLS
  standard error, no autocorrelation correction) is removed, anchored at 2005 (the middle of
  1995–2014). Sanity check: the trend implies 4.7 cm of rise from 2005 to 2020; AR6
  gives 4.6 cm for 2020 relative to 1995–2014.
* **Block maxima:** July–June "season" maxima, because 81% of the maxima fall in the
  Northeast Monsoon (Nov–Feb) and calendar years would split that season. Seasons with <80 %
  hourly coverage are dropped, leaving 37. Largest: 1.94 m on 1999-12-23.
* **GEV** by maximum likelihood (own likelihood, cross-checked against `scipy` in tests):
  μ = 1.566, σ = 0.065, ξ = 0.04 (95 % bootstrap -0.35 to 0.28; a likelihood-ratio
  test cannot reject Gumbel, p = 0.70). Return levels with 95 % non-parametric bootstrap
  intervals (1,000 resamples):

  | Return period | Level (m above MSL 1995–2014) | 95 % CI |
  |---|---|---|
  | 10 yr | 1.72 | 1.66–1.78 |
  | 100 yr | 1.90 | 1.72–2.15 |
  | 1,000 yr | 2.09 | 1.75–2.88 |

* **Cross-checks:** peaks-over-threshold with a GPD (99.9th-percentile threshold, 72 h runs
  declustering, 124 clusters, 3.2 per year) gives a 100-yr level of 1.88 m;
  removing each year's own mean instead of a linear trend gives 1.92 m (CI upper bound
  2.35 m).

![Return levels](outputs/figures/return_levels.png)

### 2. Sea-level rise — IPCC AR6

Total relative sea-level change (including vertical land motion), medium-confidence workflow,
at the AR6 location for Tanjong Pagar (PSMSL 1746), relative to 1995–2014. The file is pulled
out of the 9 GB Zenodo archive with HTTP range requests (only the ~72 MB per scenario is read).

| Scenario | 2050 median [likely] (m) | 2100 median [likely] (m) |
|---|---|---|
| SSP1-2.6 | 0.18 [0.10–0.27] | 0.43 [0.23–0.67] |
| SSP2-4.5 | 0.19 [0.12–0.28] | 0.54 [0.35–0.81] |
| SSP5-8.5 | 0.22 [0.14–0.31] | 0.76 [0.55–1.08] |

Scenario still-water level = GEV return level + AR6 median (likely-range bounds give the
bracketed areas). The 17th/83rd percentiles are AR6's "likely" range; AR6's low-confidence
high-end ice-sheet storyline is **not** included, so these are not worst cases. (Official
Singapore planning figures cite up to 1.15 m of mean-sea-level rise by 2100 and higher combined
extremes; this study does not reproduce those.)

![AR6](outputs/figures/ar6_slr.png)

### 3. Inundation — connected bathtub on Copernicus GLO-30

* DEM: Copernicus GLO-30 (two 1° tiles, 1 arc-second ≈ 31 m), heights above the EGM2008
  geoid. It is a **surface** model: roofs and tree canopy are included.
* **Geoid → local MSL:** mean sea level is not the geoid. The offset (mean dynamic topography)
  from DTU22MDT around Singapore is 1.15 m, so z_MSL = z_EGM2008 − 1.15 m. As a plausibility
  check, with the offset 20% of Singapore's land is < 5 m above MSL, vs 13% without
  it; the government figure is "around 30 %" (NCCS), and a surface model should under-count low
  ground, so the offset moves the DEM in the right direction. DTU22MDT is defined
  against the XGM2019e geoid, not EGM2008; the difference between the two around Singapore is not
  corrected and adds to the uncertainty of the offset. Results are shown for ±0.3 m and for no offset.
* **Sea vs inland water:** GLO-30 flattens water to 0 m. Zero cells connected to the raster edge
  and outside the URA land polygons are open sea. Cells at or below zero inside the land polygons
  (Marina, Pandan and other barrage reservoirs, ponds) and any exactly flat patch ≥ 300 cells
  (other reservoirs, flattened to a single height) are inland water, held at their regulated
  level: they neither flood nor convey seawater. Without this rule Marina Reservoir counted as
  open sea and flooded Kallang at present-day 10-yr levels. The rule also catches 1.4 km² of cells with
  negative, uneven heights, the largest group on Pasir Panjang Terminal, which are more likely noisy low
  ground than water. Counting them as ground raises the 2020 100-yr area from 7.9 to 8.3 km² and the
  2100 SSP5-8.5 area from 13.7 to 14.2 km² (`below_zero_as_ground` in
  [outputs/sensitivity_area.csv](outputs/sensitivity_area.csv)); the headline table leaves them out.
* **Connectivity:** a land cell floods at still-water level *h* only if a path of cells all
  below *h* links it to the open sea (4-connected). Instead of one flood fill per scenario,
  a priority flood computes each cell's *fill level* (the minimax path height) once; then
  flooded(h) = fill < h for any h. Tests check it cell-for-cell against connected-component
  labelling. 8-connectivity raises the 2100 SSP5-8.5 100-yr area to 14.8 km².

![Area vs level](outputs/figures/area_vs_level.png)

### 4. A genuine numerical model: 2-D local-inertial storm tide

`src/sgci/inertial.py` solves the local-inertial shallow-water equations (Bates et al. 2010;
de Almeida et al. 2012): face discharges with semi-implicit Manning friction and θ = 0.7
neighbour weighting (without it, a dam-break test on synthetic building-like terrain pushed
water well above the boundary level; see `test_theta_blending_damps_dam_break_overshoot`),
cell-centred depths, CFL-limited time step, prescribed water
level in sea cells, walls at inland water.

* **Verification:** against the analytical moving-front solution (Hunter et al. 2005) at
  n = 0.03 the depth RMSE is 8.0 cm (3.4% of the maximum depth); a lake at rest
  stays at rest to 1e-9 m; volume is conserved (largest relative mass error in the runs
  below 7e-13).
* **Experiment:** a 180 × 180-cell mainland sub-domain (103.744–103.794°E, 1.255–1.305°N, the south-west waterfront
  around Pasir Panjang) centred on the densest mainland bathtub flooding, forced by the observed 1999-12-23 storm-tide hydrograph (±36 h, detrended)
  raised so that its peak equals the 100-yr SSP5-8.5 2100 level (2.66 m).
  Cold start: land connected to the sea below the initial stage starts wet, so the run does not
  begin with an artificial dam break. Cells count as flooded at ≥ 5 cm maximum depth. In every
  run the highest water level reached on land is at most 0.03 m above the peak stage.
* **What the site is:** most of the low ground here is Pasir Panjang Terminal, whose Phase 3–4 land was still being
  reclaimed during the DEM's 2011–2015 acquisition (MPA's 2014 report gives March 2015 as
  the finish date). The low heights and water patches there are probably unfinished ground, not today's terminal.
* **Areas in this section** use nominal 30 m cells (900 m²); the real cells are 30.9 m, so multiply by
  1.06 to compare with the headline table.

| Run | Flooded (km²) |
|---|---|
| Bathtub, same sub-domain | 1.57 |
| 2-D model, base (n = 0.035, 30 m, α = 0.7) | 1.55 |
| Peak level reached over 6 h, then held (bathtub assumption) | 1.57 |
| Half time step (α = 0.35) | 1.54 |
| n = 0.02 / n = 0.06 | 1.56 / 1.54 |
| 60 m / 90 m grid | 1.47 / 1.62 |

The model floods 98% of the bathtub area; holding the peak level constant gives
100%, i.e. the model reproduces the bathtub when the bathtub's own assumption is imposed,
and the 2% gap is the effect of finite event duration. Halving the time step changes the
area by 0.5% (time-step converged) and Manning n from 0.02 to 0.06 by less than 3 %.
Re-running on the DEM averaged to 60 m / 90 m changes the flooded area by −5% / +5%; the
bathtub on the same coarse grids gives 1.47 / 1.68 km², so the model still floods 100% / 97%
of it. Coarsening changes the terrain itself, so this is a sensitivity, not proof of grid
convergence. Conclusion for this DEM: the low ground is close to the shore and fills within one
high tide, so the bathtub is only mildly conservative here — a site result, not a general one.

![Model vs bathtub](outputs/figures/model_vs_bathtub.png)

### 5. Exposure

* Buildings: 126,346 OSM building centroids. Because the DSM records roof height at the
  building itself, a building counts as exposed if a flooded cell lies within 2 cells (~60 m).
* Residents (proxy): Census 2020 population per subzone × share of that subzone's buildings
  that are exposed. This assumes residents are spread evenly over buildings; it is a proxy.
* Roads: OSM drivable road centrelines (10,108 km in Singapore), sampled every ~10 m;
  a sample counts if its own cell floods (elevated expressways correctly stay dry).
* MRT: LTA station exits (613 exits, 188 station names); a station counts if any exit is
  within ~60 m of flooding. For 100-yr SSP5-8.5 2100: Marina Bay, Marina South, Marina South Pier.

## Limitations (read before quoting any number)

1. **DEM:** Copernicus GLO-30 is a radar surface model (TanDEM-X, acquired 2011–2015) with
   metre-level vertical error in built-up and vegetated areas; buildings and canopy make ground
   look higher (flooding under-estimated), while radar noise on flat terminals and reclaimed
   land can make it look lower. Land reclaimed after acquisition (Tuas, Pulau Tekong polder) is
   wrong or appears as water. In all, 81 km² of the land polygons is treated as water and can never
   flood here (North-Eastern Islands 24, Tuas 15, Western Water Catchment 9 km²): reservoirs, but also
   newer reclamation and patches inside port terminals.
2. **Datum:** the 1.15 m geoid-to-MSL offset comes from a global altimetry MDT that is
   least reliable at the coast; ±0.3 m changes the headline area by tens of percent.
3. **Not modelled:** sea walls, revetments, tidal gates, pumps and drains; waves and wave
   set-up; rainfall and river flow (compound flooding); land subsidence beyond AR6's VLM term.
4. **Statistics:** 37 seasons support a 100-yr estimate with a wide interval; the 1,000-yr
   value is shown only to illustrate that width. Extremes are assumed stationary apart from
   the mean-sea-level shift.
5. **Exposure:** OSM completeness varies; residents are a building-weighted proxy; a "building
   within ~60 m" is not a flooded building.
6. **2-D model:** one sub-domain, one hydrograph shape, uniform roughness, no infiltration.

## Reproduce

```bash
pip install -r requirements.txt
python scripts/run_pipeline.py        # downloads ~350 MB into data_cache/ (git-ignored); the 2-D model needs ~90 CPU-minutes
python scripts/make_figures.py
python tools/check_readme_numbers.py --write
```

The OSM extracts used here date from 2026-11-06; a fresh download will move the building and road counts a little.

Checks (all run in CI on committed outputs, no downloads):

```bash
python -m pytest -q                    # unit tests + output consistency
python tools/check_readme_numbers.py   # every README number recomputed from outputs/
python tools/mutation_check.py         # planted bugs must each fail a test
```

## Data sources and licences

| Data | Source | Licence / terms |
|---|---|---|
| Hourly sea level, Tanjong Pagar (UHSLC 699) | University of Hawaii Sea Level Center, research-quality data | Freely available; cite Caldwell, Merrifield & Thompson (2015), NOAA NCEI accession 0019568 |
| AR6 regional sea-level projections | Garner et al. (2021), Zenodo 10.5281/zenodo.6382554; Fox-Kemper et al. (2021) | CC BY 4.0 |
| Copernicus GLO-30 DEM | ESA / Copernicus, via AWS Open Data (`copernicus-dem-30m`) | Free use incl. redistribution of derived products with attribution: © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under COPERNICUS by the EU and ESA |
| DTU22MDT mean dynamic topography | DTU Space, [doi:10.11583/DTU.26947894](https://doi.org/10.11583/DTU.26947894) | CC BY 4.0; cite Knudsen et al. (2021) |
| Planning areas, subzones (MP2019, no sea) | URA via data.gov.sg | Singapore Open Data Licence v1.0 |
| Resident population by subzone (Census 2020) | SingStat via data.gov.sg | Singapore Open Data Licence v1.0 |
| MRT station exits | LTA via data.gov.sg | Singapore Open Data Licence v1.0 |
| Buildings, roads | © OpenStreetMap contributors, Overpass API | ODbL 1.0 (derived counts and the flood layer are published with attribution) |
| Basemap (web map) | OpenFreeMap / OpenMapTiles, © OpenStreetMap contributors | Free, no key |

No dataset needed an account or API key. Raw downloads are cached in `data_cache/` and not
committed; only small derived outputs are.

## Repository layout

```
src/sgci/        fetch, tide, eva (GEV/GPD), slr (AR6), dem (datum), inundation, inertial, exposure
scripts/         run_pipeline.py, run_model.py, make_figures.py, build_report.py
outputs/         derived tables, JSON and figures (committed)
docs/            GitHub Pages web map (MapLibre GL) and its data
report/          technical report (Markdown source and PDF)
tests/, tools/   unit tests, README-number check, mutation check
```

MIT licence (code). Data remain under their own licences above.
