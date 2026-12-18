# Satima: Polar-Orbiting Imagers (PO)

> This is the detailed documentation for **PO (polar-orbiting imagers)**, rewritten from the original Satima-PO. For how to run the integrated version, the data listing, the layered config files
> (`Satima.toml` + `Satima-PO.toml`), the interface language, the image modes (native / dpi) and the continuity rules for polar orbiters, see [README.en.md](../../README.en.md).
> PO is the family that changed most of the three: the differences from the original Satima-PO are listed under "Differences from the original three programs" in the README.

Single channels (reflectance, brightness temperature with colormaps, DNB) and true color from VIIRS, MODIS, AVHRR, METimage, OLCI, SLSTR, SGLI, FY-1C/1D MVISR, Landsat, GOSAT / GOSAT-2 CAI and others.
The 8 scripts, originally independent of each other, were first integrated into Satima-PO and then merged into Satima; the calibration and algorithms of each format remain in its own script.
FY-1C/1D MVISR (`MVISR-L1B`) was rewritten from `SatimaV3-FY1D-NSMC.py` and NOAA AVHRR in NSMC format (`AVHRR-NSMC`) from `SatimaV3-NOAA-NSMC_accnumpy.py`,
both added in 2026/11 (see "FY-1C/1D MVISR" and "NOAA AVHRR/3 (NSMC format)").

## Usage

```
python Satima.py -t po               list polar-orbiting imager data only
python Satima.py -f VIIRS-HDF5       search one format only
```

```
1   S-NPP     VIIRS    HDF5   2023/05/26 04:03-04:10Z   NOAA       22 bands   5 files
2   METOP-B   AVHRR3   NAT    2026/04/12 09:31-11:13Z   EUMETSAT   IR/VIS
Input the index (several: (3,5) or [1,3,5]): 1
Projection: 1.MERC  2.CYL  3.LCC
Input the projection (Enter = MERC):
Map center (lat lon): 18 121
Range (degrees of latitude / longitude from the center; one number = both): 5 8
(channel / product menu of each format)
Select colormap (several allowed, 0 = all): 0
Image width (…; Enter = native sampling interval …):
Image title: Haikui
```

* One row of the listing is **one continuous segment**: short granules such as VIIRS (about 85 seconds per file), METimage (about 1 minute) and MODIS (5 minutes), when of the same satellite and
  contiguous in time, are joined into one entry automatically, and the notes column shows the number of files and of missing files. Whole-orbit files such as AVHRR each get their own row. For the rules see "Continuity rules for polar orbiters" in the README.
* VIIRS is no longer one row per band: after the data is selected, the menu lists the channels that every granule of this segment has, plus true color when M3 / M4 / M5 (plus I1) are all present.
* Map range: `Satima-PO.toml` defaults to `[map] range_input = "center"` (the center is asked first, then the range, as in the original Satima-PO);
  4 numbers are taken as south north west east. The center longitude may be given in -180\~180 or 0\~360, and ranges across the date line can be plotted directly.
* **Center time**: the time on the image and in the file name is the actual observation time of the pixel closest to the center point. Center point = the center you input; when the four edges are input it is the midpoint of the range.
* For infrared channels the highest brightness temperature near the center point is printed (`[eyetemp]`), so when plotting a typhoon put the center on the eye.
* Colormaps, true color styles and DNB scalings can all be multi-selected; `0` = all.
* The band name in the image annotation and file name follows GEO: `BAND-04`, `BAND-03A` (`B04`, `B03A` before 2026/11); the native channel names of VIIRS (`I05`), SGLI (`VN11`) and METimage are unchanged.
* The title (formerly Picname) is asked by default (`[title] ask = true` in `Satima-PO.toml`) and may be left empty; it is put into `{title}` of the file name. PO defaults to `[title] draw = false`, so the title is only used in the file name and not drawn on the image; with `true` it is also drawn at the lower left corner (the common default, as in GEO and MW).

## Config file highlights

| Item | Setting | File |
|---|---|---|
| Data / output directories | `[general] data_dir`, `output_dir`; relative paths are relative to the folder containing `Satima.py`; the output directory may contain fields, e.g. `plot/{sensor}/{time:%Y%m%d}` | common |
| Coastline | `[coastline] draw / color / linewidth`; the resolution is in `[map] resolution` | common (PO overrides it to green 0.5) |
| Annotation | `[annotation] draw = false` turns it off; or individually `[[output.image]] annotation = false`; text template `[annotation] text` | common |
| File name | `[output] filename`; empty fields are omitted automatically; PO also has `{res}` (MODIS, SGLI) | common |
| Image mode | `[image] mode = "native"` (native resolution) or `"dpi"` | common |
| dpi | One image per `[[output.image]]`: `dpi`, `suffix` (used only with `mode = "dpi"`) | common |
| Background color | `[image] background` (outside the swath); OLCI and SGLI set it to white in `[readers.<format>.image]` | common / PO |
| Range warning | `[general] range_warning`: when the half-width exceeds this value, a reminder about memory use is given | PO |
| Merging of long files | `[swath] merge`, `merge_gap` | PO |
| Eye temperature | `[eyetemp] enable / radius_deg / legacy_counts` | PO |
| AVHRR navigation from the TLE | `[tle] station_l1b` (station 1b files), `[tle] gac` (GAC of NOAA-15 and later); both on by default, false = use the navigation in the file | PO |
| HRPT reception error repair | `[hrpt] repair = true`: correction only while reading AVHRR-L0 (bits flipped back, realignment, time codes), no estimated values; off by default | PO |
| Landsat saturated pixels | `[landsat] saturation`: `"max"` drawn brightest (default), `"value"` keeps the saturation value (the official value), `"nan"` treated as missing | PO |
| Landsat pan sharpening | `[landsat] pansharpen`: ETM+ / OLI true color over small areas (output finer than 30 m) is ratio-sharpened with B8 (15 m) (default true) | PO |
| White point of the Landsat true color CLOUD / CLOUD-SWIR modes | `[landsat] cloud_white`: corrected reflectance drawn as full white (default 1.3) | PO |
| Brightness of the GOSAT-2 CAI-2 true color | `[cai] brightness`: the corrected linear reflectance is multiplied by this factor before the style is applied (default 0.9, slightly darker so the eyewall is not clipped to flat white; 1.0 = no adjustment; both views) | PO |
| Landsat true color where all three channels are saturated | `[landsat] tc_saturated`: `"white"` drawn brightest (default), `"gray"` gray ramping to 0.99, `"swir"` the gray times the SWIR2 (B7) brightness pattern (cloud-top detail); the last two are not measurements and add `-SATGRAY` / `-SATSWIR` to the title and file name | PO |
| SGLI saturated pixels | `[sgli] saturation`: `"max"` drawn brightest (default), `"value"` keeps the saturation value (the official value), `"nan"` treated as missing, `"lowgain"` replaces VN07 / VN10 with the low-gain VN08 / VN11 of the same wavelength; `saturation_warning`: reminder when more than this percentage of the crop is saturated | PO |
| Colormap menu | `[colormap] ir / wv`; items can be added, removed or reordered | PO |
| Per-format settings | `[readers.<format>.<section>]`, e.g. `[readers.MODIS-L1B.general] data_dir = "D:/modis"` | any |

Examples of default file names: `Haikui.JPSS-1.VIIRS.I5.BD.202608190028Z.png`; the second image in dpi mode `S-NPP.VIIRS.I1.202305260403Z.500DPI.png`

## Sampling and image size

Every sample of the swath carries its own latitude / longitude. The two image modes draw in the same way (`satima/po/canvas.py`); only the way the image size is determined differs:

| | `mode = "native"` | `mode = "dpi"` |
|---|---|---|
| Image size | One pixel at the map center = the native sampling interval (`[image] size` can enlarge it by an integer factor or set the width) | The dpi of `[[output.image]]` x the matplotlib default size in inches (a square range at 1000 dpi is about 3700 pixels high) |
| Number of images | One (`[image] suffix` fills `{suffix}` in the file name) | One per `[[output.image]]` |
| Values | Nearest neighbour: each pixel takes the nearest valid sample; values are not interpolated | Same as left (pcolormesh is no longer used) |

- The **native sampling interval** is measured from the latitude / longitude of the data being plotted (the finer of the along-scan and along-track intervals inside the range), so no per-format setting is needed; the 250 m / 375 m of sharpened true color
  is also handled automatically. When the map range does not include nadir, what is obtained is the finest interval inside the range (pixels at the swath edge are larger anyway).
- `[image] size`: `"native"`, `"x2"`\~`"x8"` (integer multiples) or a fixed width (pixels). When the width is below `min_size` (default 2000) it is automatically enlarged by an
  integer factor of at least `min_scale` (default 4); when the long side exceeds `max_size` the largest integer factor that fits is used instead; `min_size = 1` turns the automatic enlargement off.
- The output grid is the regular grid of the shared map (MERC / CYL / LCC, WGS84). The nearest sample is found with a KD-tree on the map plane: Mercator and LCC are
  conformal projections, so nearest on the plane is nearest in reality; for equidistant cylindrical the east-west direction is first multiplied by the cosine of the central latitude to make it approximately isotropic (with a very large latitude range there is a slight deviation at the edges).
- Pixels farther from the nearest sample than about half a sample cell at that location are treated as outside the swath and show `[image] background`. Samples with invalid data take no part in the sampling, so
  bow-tie overlaps and VIIRS bow-tie deletion areas are filled in by valid pixels of adjacent scans; the gaps between scans near nadir
  (Aqua MODIS after its orbit was lowered) are filled in too. The gap from missing files exceeds the distance limit and is left blank, not filled.
- When the output pixels are coarser than the sampling (a large range in dpi mode, or a smaller width was specified), it amounts to subsampling.
- When "0 = all colormaps" is selected the sampling is computed only once; when dpi mode outputs several images each one is sampled once, while the reader reads and calibrates the files only once.
- The LCC frame is the smallest rectangle covering the whole latitude / longitude range, so its four corners extend beyond the input range; when cropping the data the reader uses the latitude / longitude range actually covered by the frame.

## Formats at a glance

| Script | Satellite / sensor | Files | Products |
|---|---|---|---|
| VIIRS-HDF5 | S-NPP, NOAA-20/21 VIIRS | `SV*_ops.h5` + GMTCO / GITCO / GDNBO (or GMODO / GIMGO); CLASS packaged files can also be read | Single channels, DNB (4 scalings), TrueColor-M / TrueColor-I |
| MODIS-L1B | Terra, Aqua MODIS | `MOD02*/MYD02*` + MOD03/MYD03: C6.1 (`.061.*.hdf`) and C7 (`.007.*.nc`, listed as C7) | Thermal infrared, all reflective bands (the 1 km file has B8–B19, B26 and B1–B7 aggregated), true color (RGB / CORR / WV) |
| AVHRR-NAT | Metop-A/B/C AVHRR/3 | `AVHR_*_1B_*.zip` (EPS native) | CH1–CH5 |
| AVHRR-NC | Metop-A/B/C AVHRR/3 | `W_XX-EUMETSAT-...METOP*.nc` | CH1–CH5 |
| METimage-NC | Metop-SG METimage (VII) | `*VII-1B*.zip / .nc` | 20 channels, true color (General / CIRA / Worldview) |
| OLCI-SAFE | Sentinel-3 OLCI | `S3*_OL_1_*.SEN3` (zip / tar / folder) | Oa01–Oa21, true color (RGB / CORR / WV) |
| SLSTR-SAFE | Sentinel-3 SLSTR | `S3*_SL_1_RBT*.SEN3` (zip / tar / folder) | S1–S6 reflectance, S7–S9 brightness temperature |
| SGLI-HDF5 | GCOM-C SGLI | `GC1SG1_*_1BSG_*.h5` | VN01–VN11, SW01–SW04 reflectance, TI01–TI02 brightness temperature, true color (RGB / CORR / WV); PI01 / PI02 (polarization intensity I) reflectance from POL files |
| MVISR-L1B | FY-1C/1D MVISR | `FY1?_AVHRR_HRPT_L1_*.L1B` (NSMC HRPT 1B) | CH1–CH10: CH3–CH5 brightness temperature, the others reflectance; true color (RGB / CORR / WV) |
| AVHRR-NSMC | NOAA-15~19 AVHRR/3 | `NA??_AVHRR_HRPT_L1_*.L1B` (NSMC HRPT 1B) | CH1–CH5 (CH3A / CH3B switched by scan line) |
| AVHRR-L1B | TIROS-N~NOAA-19, MetOp AVHRR/1, /2, /3 | NOAA Level 1b (POD / KLM): CLASS `NSS.GHRR/LHRR/HRPT/FRAC.*`, Chiba University HRPT (including `.l1b.bz2`), also `.gz` / `.bz2` / `.xz`; **detected by content, not by file name** | CH1–CH5 (CH3A / CH3B switched by scan line on AVHRR/3; no CH5 on AVHRR/1) |
| MERSI-HDF5 | FY-3A/B/C MERSI-1, FY-3D MERSI-II, FY-3E MERSI-LL, FY-3F/H MERSI-III, FY-3G MERSI-RM | `FY3?_MERSI_*_L1_*_{1000M,0250M,0500M}_*.HDF` + GEO1K / GEOQK / GEOHK (NSMC) | single channels (250 m / 500 m / 1 km), low-light LL (3 scalings), true color (General / CIRA / Worldview) |
| VIRR-HDF5 | FY-3A/B/C VIRR | `FY3?_VIRRX_GBAL_L1_*_1000M_MS.HDF` (+ GEOXX for FY-3C) | CH1–CH10: CH3–CH5 brightness temperature, the rest reflectance; true color (General / CIRA / Worldview) |
| AVHRR-L0 | TIROS-N~NOAA-19 AVHRR/1, /2, /3 | HRPT raw frames (Level 0) recorded by a receiving station: `.raw`, `.raw.xz` etc., Chiba University `.l0.bz2` / `.gi.bz2`, also inside a `.tar`; **detected by content**; navigation needs TLEs | as AVHRR-L1B |
| GLI-L1B | ADEOS-II GLI | JAXA HDF4: 1 km `A2GL1*_PV1B*` (VNIR), `_PS1B*` (SWIR), `_PM1B*` (MTIR) and 250 m `A2GL2*_P01B*`; consecutive scenes are joined automatically | 1 km: 9 visible, 6 SWIR, brightness temperature ch30–36, true color (13/8/5); 250 m: ch20–23, 28, 29, true color (22/21/20) |
| VIRS-L1B | TRMM VIRS | NASA PPS: `1B.TRMM.VIRS.*.V07A.HDF5`, `.V08A.nc` and the older `1B01.*.7.HDF` (HDF4) | CH1, CH2 reflectance, CH3–CH5 brightness temperature |
| LANDSAT-L1 | Landsat 1–9 MSS / TM / ETM+ / OLI-TIRS | USGS L1 GeoTIFF (Collection 1 / 2): `L???_L1*_MTL.txt` + one `_B<n>.TIF` per band (data directory or one subfolder below; EarthExplorer `.tar` and old C1 `.tar.gz` need not be extracted); adjacent scenes of one pass are joined automatically | reflectance / brightness temperature of each band (menu number = band number), true color (RGB / CORR / WV / CLOUD / CLOUD-SWIR; TM, ETM+, OLI; 15 m pan sharpening for ETM+ / OLI over small areas) |
| MODIS-L0 | Aqua, Terra MODIS | Level 0 packets (PDS): LAADS `MYD00F` / `MOD00F.*.001.PDS(.bz2/.xz)`, direct-broadcast `P1540064*` / `P0420064*.PDS`; **detected by content**; navigation needs TLEs; calibration LUTs via `tools/fetch_modis_luts.py` (`[modis] lut` picks C6.1 / C7 / OC) | thermal IR (day and night), reflective B1–B19, B26 and true color (day) |
| CAI-L1B | GOSAT TANSO-CAI, GOSAT-2 TANSO-CAI-2 | NIES HDF5: CAI-2 `GOSAT2TCAI2*_1BCCL1B*.h5`, CAI `GOSATTCAI*_1BTRB0*.h5` (CAI not yet verified with a real file); adjacent frames of the same pass are joined automatically | CAI-2: forward B1–B5, backward B6–B10 reflectance (menu number = band number), true color (forward B3 / synthetic green / B2, backward B8 / B7 / synthetic blue; General / CIRA / Worldview); CAI: band 1–4 reflectance |

SGLI VN / SW / PI reflectances follow the official definition rt = πL·d²/F0 (Sun–Earth distance corrected, **not divided by cos(solar zenith angle)**;
GCOM-C Data Users Handbook 4.1.3 (4), the same convention as MODIS, AVHRR and GLI); before 2026/12 Satima divided by cos. The RGB true color mode is the
official combination (linear composite of VN08 / VN05 / VN03 rt). Most VN channels saturate over cloud (rt): VN01 0.75, VN02 0.61, VN03 0.83, VN04 0.26,
VN05 0.66, VN06 0.18, VN07 0.16, VN08 0.49, VN10 0.13; only VN09 (0.97) and VN11 (1.09) stay unsaturated over a typhoon's central dense overcast,
so use VN11 (868.5 nm) to plot clouds.
Saturated pixels in single-channel images (VN / SW / PI) are drawn brightest by default (as in MODIS-L1B and GLI-L1B); `[sgli] saturation` can keep the
saturation value instead (the official value, a flat gray over cloud; the behavior before 2026/12), treat them as missing, or replace them with the low-gain
channel of the same wavelength (VN07 ← VN08, VN10 ← VN11; drawn brightest where the low gain saturates too). True color is not affected.
SGLI TI02 used the brightness temperature columns of TI01 by mistake (4.8 K too cold at 300 K, 4.2 K too warm at 200 K); fixed on
2026/12/01, after which the split-window difference TI01 − TI02 over warm ocean is about 2.8 K (6.6 K before). Navigation checked
against coastlines with the 2024/10/07 Milton files: VN11 and SW03 are within 0.03\~0.23 km (less than one 250 m pixel); the 1 km SW01
is aligned correctly with the 250 m grid (row i = 250 m rows 4i\~4i+3).
Adjacent SGLI scenes overlap by about 35 s (240 rows at 1 km): the overlapping rows have identical navigation and DNs that differ only slightly
(stray light correction); after merging they are sampled by nearest neighbour, so there is no seam (checked with the 2026/10/21 typhoon files).
SGLI POL files (`*_1BSG_POLDK_*`, polarization telescope at 1 km, about half an orbit per file) provide the intensity I of PI01 (673.5 nm) and PI02 (868.5 nm).
The telescope is tilted 45° forward / backward along track (sensor zenith above about 50°), so the parallax of high clouds can reach 20 km and the
observation time differs from VNR / IRS by about 2 minutes; PI01 saturates over bright cloud (reflectance about 0.76), so use PI02 for clouds.
A faint dark stripe in the middle of the array (around column 503) is a property of the data.

Start and end times of each format: for VIIRS, METimage, AVHRR-NAT, OLCI and SLSTR they are taken from the file name; MODIS, MERSI and VIRR file names only have the start time, so the nominal 5 minutes is assumed;
AVHRR-NC file names have no end time, so the listing shows only the start time (files within 10 minutes of each other are still joined into one segment); SGLI uses Scene_start_time / Scene_end_time from the file. AVHRR-NAT and AVHRR-NC read only one file at a time.
For MVISR, AVHRR-NSMC and AVHRR-L1B the start and end times are taken from the header of the file (to the millisecond); GLI and VIRS also use the header; CAI-2 uses startDate / endDate (forward view) in the file Metadata, CAI the first and last frameAttribute/time. For AVHRR-L0 they come from the time codes and the number of frames.

### VIIRS files

* File name `<product[-product…]>_<satellite>_d<date>_t<start>_e<end>_b<orbit>_c<creation time>_<origin>_ops.h5`. An ordinary file has only one product (`SVM15`, `GMTCO`…);
  NOAA CLASS packaged files list the contained products at the start of the file name (`GMTCO-SVM03-SVM04-SVM05_…`, `GDNBO-SVDNB_…`). The two kinds can be mixed:
  the program records which channels and geolocation each file contains, and each channel and each geolocation points to the file that contains it. The group names inside the HDF5 are the same in both kinds of file.
* Geolocation: M channels `GMTCO` → `GMODO`, I channels `GITCO` → `GIMGO`, DNB `GDNBO`. Left of the arrow is the terrain-corrected version; the right one is used only when the left one is not found,
  and this is noted on screen. The Rayleigh correction of true color uses sea level when the geolocation file has no height data.
* DNB: when `GDNBO` has `Latitude_TC` / `Longitude_TC` (terrain-corrected), they are preferred.
* When there are several files for the same product of the same granule, the one with the latest creation time (`c…`) is used.
* Once the range is known, only the granules that intersect the map are read (judged from one point every 64 pixels, with 2 degrees added outside the range), plus one extra before and after.
* Channels that only some of the granules in a segment have are also listed in the menu (with a notice); after one is selected, granules without that channel are skipped. When a channel needed for true color is missing in any granule, the program stops and points out which one.
* Channels that have data but no geolocation file are not offered in the menu; the channel column of the data listing says which kind is missing (e.g. `0 bands, no GITCO`).
* When only one product can be selected, the program does not ask.
* The DNB ERF + saturation correction (scaling 3) counts the saturated fraction over the loaded area, so the result depends on which granules were loaded (now the granules that intersect the map plus one before and after).
* **Verification status** (2026/11, real files of S-NPP, NOAA-20 and NOAA-21): for the I5 colormap, I1, M5, DNB (ERF), TrueColor-M and TrueColor-I, the center time and eye temperature
  are the same as the original Satima-PO and the images are visually consistent; granule continuity, reading only the intersecting granules, selecting several segments at once, the missing-geolocation notice and `Latitude_TC` were all run with real files.
  Packaged files were tested with files assembled from real data (`tests/pack_viirs.py`); the output is pixel-identical to that from the separate files.
  **No real files to test yet**: original packaged and aggregated files downloaded from CLASS, `GMODO` / `GIMGO`, M-band brightness temperatures (M12\~M16), removal of duplicate files and marking of missing files
  (the latter items were only run with the synthetic files of `tests/fake_viirs.py` to confirm that the workflow runs through).

### Fengyun-3 MERSI (MERSI-HDF5)

* One reader for five MERSI types: FY-3A/B/C MERSI-1, FY-3D MERSI-II, FY-3E MERSI-LL, FY-3F/H MERSI-III and FY-3G MERSI-RM; the instrument column
  of the listing shows which one. Format and calibration follow the "L1 data instruction" documents of each satellite on the NSMC document page
  (<https://satellite.nsmc.org.cn/DataPortal/cn/support/document.html>).
* Files: `FY3X_MERSI_{GBAL|GRAN}_L1_YYYYMMDD_HHmm_<kind>_{MS|Vn}.HDF`, 5 minutes per granule. Data `1000M` / `0250M` / `0500M` (FY-3G),
  geolocation `GEO1K` / `GEOQK` / `GEOHK` (FY-3G) / `GEOXX` (FY-3A/B 250 m), in the same folder. Contiguous granules are joined automatically;
  when a granule has several versions of the same kind (`V0`, `V1`) the higher version is used.
* The menu is grouped by resolution (250m / 500m / 1km) into reflectance, brightness temperature and low light; a channel available at two
  resolutions is listed at both. True color (channels 3, 2, 1 of MERSI-1/II/III) is offered at 250 m and 1 km. When segments of different MERSI
  types are selected at once, later segments are matched by kind and wavelength (e.g. MERSI-II CH24 to MERSI-LL CH06).
* Latitude / longitude: geolocation file of the same resolution → (250 m) GEO1K interpolated scan by scan → tie points in the data file (every
  5 / 20 pixels); the last two are noted on screen. Compared on FY-3H (which has both GEOQK and GEO1K): GEO1K interpolation differs from GEOQK by
  33 m (median); tie points differ by only 3 m over the sea but are **not terrain corrected**: 0.4 km (median) and 2.3 km (99%) above 1500 m.
* Angles for true color and low-light scaling come from GEO1K / GEOHK (interpolated from 1 km for 250 m); without them (e.g. only 0250M +
  GEOQK) solar angles are computed from time and lat/lon and satellite angles from the sub-satellite track (where the along-scan spacing of the
  tie points is smallest) and the satellite height. For FY-3D 1 km true color, computed instead of GEO1K angles change the CREFL result by at
  most 1/255.
* Only the needed part is read: once the range is known, the tie points tell which scans and columns are inside the map (plus 0.3 degrees), and
  only that block is read (a whole 250 m granule is 8000 x 8192).
* Reflectance: the NSMC calibrated reflectance Ref = (k0 + k1 dn + k2 dn²) / 100 (MERSI-RM: k0 + k1 dn), i.e. π L / E0 without dividing by
  cos(solar zenith); single channels are drawn with this value (gray 0\~1). True color multiplies by the squared Earth-Sun distance ratio,
  applies the sun-zenith correction and then CREFL (there are no official FY-3 coefficients: O3 / H2O are borrowed from the nearest MODIS bands,
  the Rayleigh optical depth is computed from the equivalent central wavelength).
* Brightness temperature: radiance → inverse Planck at the equivalent central wavenumber Te → Tbb = A Te + B (the NSMC formula). The equivalent
  central wavelength comes from the file (`Effect_Center_WaveLength`), A and B from `TBB_Trans_Coefficient(_A / _B)`; the document tables are used
  when they are missing or implausible. satpy uses the nominal wavelength and (Te − B) / A and differs from this by 0.1\~1.4 K (FY-3D CH24:
  1.4 K; equivalent central wavenumber 933.364 cm⁻¹ vs 925.9 cm⁻¹ for the nominal 10.8 µm). MERSI-1 channel 5 (11.25 µm) follows satpy: the Slope
  is mistakenly 1 (should be 0.01), A, B = 1.0047, −0.8549.
* Low light (MERSI-LL LL, 0.5\~0.9 µm, similar to the VIIRS DNB): 1. ERF Dynamic 2. ERF + saturation correction (as the VIIRS DNB; radiance in
  W m⁻² sr⁻¹ converted to W cm⁻² sr⁻¹) 3. Linear (π L / E0, for day and twilight). The lunar phase is computed with Meeus' low-precision formula
  (`satima/po/dnb.py`, no ephem needed), the lunar zenith angle comes from GEO1K (90 degrees when missing). FY-3E is in a dawn-dusk orbit, so
  night granules often cross the terminator; ERF adapts pixel by pixel to the solar zenith angle.
* MERSI-II 250 m infrared shows horizontal stripes over cold clouds; they are in the data (no destriping is done here).
* **Verification** (2026/11): samples of FY-3D (Typhoon Goni 2020), FY-3E (Milton, Melissa, Kong-rey), FY-3F, FY-3G (Melissa) and FY-3H were all
  drawn (250 m / 500 m / 1 km single channels, true color in three styles, low light in three scalings); coastlines match the clouds, and
  reflectances are pixel-identical to satpy. **MERSI-1 (FY-3A/B/C) has no samples**: written from the format documents and satpy, and only run
  with synthetic files assembled from FY-3D data (`tests/fake_fy3.py`).

### Fengyun-3 VIRR (VIRR-HDF5)

* The Visible and Infrared Radiometer of FY-3A/B/C: 10 channels at 1.1 km, 5 minutes per granule (1800 scans x 2048 pixels). **No samples**:
  written from the NSMC FY-3A/B L1 Product Format and FY-3C VIRR L1 format documents and satpy `virr_l1b`, and only run with synthetic files
  (`tests/fake_fy3.py`).
* Files: `FY3X_VIRRX_GBAL_L1_YYYYMMDD_HHmm_1000M_MS.HDF`; FY-3C also has a `…_GEOXX_MS.HDF` geolocation file, FY-3A/B keep lat/lon, angles and
  time in the data file.
* Reflectance % = DN x k + b (`RefSB_Cal_Coefficients`; the FY-3B values in the files are wrong, satpy's coefficients are used). Infrared: the
  per-scan `Emissive_Radiance_Scales` / `Offsets` give radiance, inverted with `Emissive_Centroid_Wave_Number` (spelled `Emmisive_…` on FY-3A/B);
  `Emissive_BT_Coefficients` are applied as Tbb = A Te + B when the A / B layout can be recognized (otherwise no correction).
* Products: single channels (CH3–CH5 brightness temperature, the rest reflectance), true color (CH1, CH9, CH7; styles as MERSI).

### FY-1C/1D MVISR

* Files: NSMC HRPT 1B, fixed-length records of 28400 bytes (big-endian); the format is in NSMC's "FY-1 (02) batch polar-orbiting meteorological satellite data format" §3.1.
  The file name says AVHRR, but the instrument is the 10-channel MVISR. One file is one received pass (about 9\~20 minutes); when several files contiguous in time are selected they are merged according to `[swath] merge`.
* Once the range is known, the scan lines that intersect the map are first picked out with the tie points (3 degrees added outside the range), and only those lines are decoded and interpolated.
* **Calibration**: every scan line carries calibration coefficients for the 10 channels. The format document says "(2,10), (1,10) holds the slopes and (2,10) the intercepts"; these are Fortran
  subscripts, and the actual storage order is slope1, intercept1, slope2, intercept2… The original script took the first 10 values as slopes and the last 10 as intercepts, so every pair was wrong; this was the main reason
  there was "no good calibration method". Correctly paired, the meaning is the same as NOAA pre-KLM 1b:
  - Visible / near infrared (CH1, CH2, CH6\~CH10): albedo (%) = slope / 2^30 × count + intercept / 2^22; reflectance = albedo / 100, not divided by cos(solar zenith angle) (same as AVHRR-NAT).
    The zero point falls on the space count (12\~29).
  - Infrared (CH3\~CH5): radiance (mW/(m² sr cm⁻¹)) = slope / 2^30 × count + intercept / 2^22; the slope is negative and is updated for every scan line from the onboard blackbody.
    Brightness temperature T\* = c2·ν / ln(1 + c1·ν³ / L), T = (T\* − A) / B; the central wavenumber ν and the band correction A, B are taken from FILTER_FUNCTIONS of the RTTOV coefficient files
    (filter functions provided by NSMC; `rtcoef_fy1_4_mvisr.dat`, `rtcoef_fy1_3_mvisr.dat`):

    | Channel | FY-1D ν (cm⁻¹) | A | B | FY-1C ν (cm⁻¹) | A | B |
    |---|---|---|---|---|---|---|
    | CH3 | 2699.586 | 3.3894 | 0.995275 | 2691.460 | 3.6385 | 0.994675 |
    | CH4 | 925.553 | 0.7552 | 0.997388 | 912.074 | 0.8458 | 0.996996 |
    | CH5 | 850.420 | 0.7725 | 0.997133 | 829.868 | 0.7262 | 0.997266 |

  - Check (5 FY-1D files, 2003\~2006): brightness temperatures about 190\~302 K; the split-window difference CH4 − CH5 has a median of 1.5\~2.3 K over warm ocean (CH4 > 290 K)
    and about 1 K over cold cloud tops (CH4 < 215 K), both in the normal range. With 1/wavelength as the central wavenumber (12.0 µm = 833 cm⁻¹) the cold-cloud difference is about 3.5 K, which is not plausible.
  - Limitations: no nonlinearity correction (neither the format document nor the files have coefficients for it). The visible coefficients are identical in all files from 2003\~2006 (presumably pre-launch),
    so sensor degradation is not reflected and absolute reflectances are only indicative (images are not affected).
* **Geolocation**: the 51 tie points are at pixels 25, 65, …, 2025 (1-based, as in NOAA LAC 1b), verified with scan angles derived from the satellite zenith angles
  (first point about −54.0°, spacing 2.16° = 40 pixels × 0.0541°). The original script spread the 51 points evenly over the whole scan line, putting the swath edges about 24 pixels off.
  Along the scan, interpolation is linear in Earth-centered Cartesian coordinates with the Earth central angle as the coordinate, extrapolating 24 pixels at both ends; leave-one-out estimates are about 0.4 km inside and about 1\~4 km at the edges
  (the tie points themselves are quantized to 1/128°, about 0.9 km). In a night infrared image with the Kanto region of Japan at the eastern swath edge, the coastline matches the land–sea temperature boundary.
* Latitude / longitude are signed integers; the original script read them as unsigned, so scan lines in the southern and western hemispheres were skipped.
* A few pixels at the edges of some channels are zeros or constant values filled in during co-registration (pixels 1\~2 of CH5/9/10, 1\~4 of CH7, the last 2 of CH3/CH8); they are set invalid.
* The last 4-byte word of each scan line holds CH9, CH10, 0 in that order (actual data; the format document says 0, CH9, CH10). The scan line count in the data header does not match the actual number of records, so it is computed from the file size.
* **True color** (0 in the channel menu): R = CH1 (0.58–0.68 µm), G = CH9 (0.53–0.58), B = CH7 (0.43–0.48); modes as in SGLI: 1.RGB, 2.CORR, 3.WV.
  - Sensor degradation: the visible coefficients are identical in all files from 2003\~2006, and have been updated in the 2011 files (CH1 slope 0.0893 → 0.1292). The TOA reflectance of thick ice cloud should be nearly neutral in the visible
    (estimated with the CREFL forward model: with 200\~400 hPa of Rayleigh above the cloud top, CH7/CH1 stays within 1.00 ± 1%), but the measured CH7/CH1 decreases year by year:

    | Date | 2003/09 | 2004/10 | 2005/07 | 2005/09\~10 (3 passes) | 2006/04 | 2006/10 | 2011/05 (new coefficients) |
    |---|---|---|---|---|---|---|---|
    | CH9/CH1 | 1.00 | 0.99 | 0.97 | 0.95 | 0.92 | 0.94 | 0.93 |
    | CH7/CH1 | 0.95 | 0.94 | 0.84 | 0.82\~0.83 | 0.77 | 0.72 | 0.85 |

    A direct composite turns yellow, more so in later years. True color therefore first applies **inter-channel gains**: the median TOA ratio of thick ice cloud over the whole pass (CH4 < −30°C, CH1/cos(θs) > 0.5, θs < 75°,
    satellite zenith < 50°) brings CH9 and CH7 in line with CH1; three passes from the same period agree within 2%. With fewer than 100 thick ice cloud samples (near the terminator),
    the measurements with the same calibration set are interpolated by date. The gains and their basis are printed at run time. Single-channel output is not affected; the absolute degradation of CH1 itself cannot be determined this way.
  - Rayleigh / ozone: there are no spectral response functions for the visible channels, so the band limits of the format document (boxcar) are averaged with solar-spectrum weighting:
    τR = 0.0577 / 0.0945 / 0.2133, aO3 = 0.0912 / 0.0911 / 0.0054 (CH1 / CH9 / CH7). Recomputing the CREFL coefficients of MODIS B1/B3/B4 and VIIRS M3/M4/M5/I1 the same way gives τR within 4% and ozone mostly within 6%.
    Ozone 0.319 cm-atm, sea level, no water vapor correction.
  - Geometry: solar zenith, satellite zenith and relative azimuth of the 51 tie points in the file, interpolated with the Earth central angle as for geolocation. Compared with astronomical calculation by pyorbital, the solar zenith differs by < 0.02°;
    relative azimuth = solar azimuth − satellite azimuth (0° = backscatter, the CREFL convention).
  - Known limitations: thick clouds are slightly cream after correction (B/R about 0.9; CREFL corrects high clouds for the full atmosphere, MODIS does the same); sun glint turns khaki at large solar zenith angles
    (CREFL assumes a Lambertian surface); clear ocean in 2003\~2006 is short of blue and looks olive (very sensitive to the CH7 calibration and τR;
    with τR = 0.18 the ocean looks normal in these three scenes, but with the new 2011 coefficients the current τR already gives a blue ocean, so this is not handled by adjusting τR).
* **Verification status** (2026/11): 13 FY-1D files (2003\~2011), all 10 channels readable; CH4 colormap, CH2 and true color (2003/09 Typhoon Dujuan, 2005/09 Typhoon Longwang, 2011/05 Yellow Sea) images visually normal.
  No FY-1C samples (coefficients included, not tested).

### NOAA AVHRR/3 (NSMC format)

* Files: NSMC's NOAA-15\~19 HRPT 1B (`NA16_AVHRR_HRPT_L1_ORB_MLT_NUL_…L1B`), 22016 bytes per record; the format is in NSMC's
  "NOAA series polar-orbiting meteorological satellite data format" §3.2. It is close to the 16-bit NOAA KLM 1b format but differs in a few places: the scaling of the visible coefficients (slope ×10¹⁰, intercept ×10⁷),
  the order of the infrared coefficients (quadratic, linear, constant) and the satellite codes (NOAA-16/17/18 = 3/11/13); the radiance conversion constants in the header are wrong (a NOAA-18 file holds NOAA-16 / 17 values) and are not used.
* Calibration: visible channels are dual-gain albedo (the intersection field is 0 before 2008 and is computed from the two lines; slope 2 of NOAA-17 CH3A overflows int32 and is derived from continuity),
  reflectance = albedo / 100. The linear infrared radiance already includes the space radiance Ns (checked with a space count of about 990), and CH4 / CH5 get the NOAA KLM nonlinearity correction;
  brightness temperature T = (T\* − A) / B with ν, A, B from the NOAA KLM User's Guide (identical to the RTTOV NOAA-18 coefficients).
* Channel 3A / 3B: the channel 3 flag in the scan line bit field has opposite meanings before 2008 and from 2010 on, and is inconsistent within a file too, so the sign of the linear term of the 3B calibration coefficients is used instead
  (negative = 3B; in 3A mode that field holds the 3A albedo coefficients), verified with the count distributions.
* Quality of the calibration coefficients: the infrared coefficients of single scan lines jump (about 1\~4 K); lines that differ from the 51-line running median by more than a threshold use the median.
  The infrared coefficients of NOAA-17 2010/10/28 are invalid for the whole file (period of AVHRR failure).
* Damaged data, not marked by the quality flags: misaligned lines (more than 10% of pixels with implausible CH4 − CH5, or discontinuous with the adjacent lines) are masked entirely,
  and runs of at most 2 such lines are interpolated from the lines above and below; single bit errors only mask the CH4 / CH5 pixels with an implausible split-window difference (so they are not taken as the maximum eye temperature);
  single-line streaks in the visible channels are replaced by the mean of the lines above and below. NOAA-16 2005/09/28 (whole pass) and 2005/07/16 north of 32°N are misaligned garbage and are masked (no data inside the range).
* Geolocation: the 51 tie points are at pixels 25\~2025 (NSMC format document), interpolated with the Earth central angle (as in MVISR-L1B). In CH2 images, the coastlines of Taiwan (scan angle about 34°) and Hainan (near the swath edge)
  match.
* **Verification status** (2026/11): 23 NOAA-16 / 17 / 18 files (2004\~2016) readable; CH4 − CH5 over warm ocean about 0.8\~3.5 K. Meranti (2016/09/13) CH4,
  Utor (2013/08/11) CH1 and NOAA-17 CH3A images are visually normal. No NOAA-15 or NOAA-19 samples.

### NOAA AVHRR Level 1b (CLASS, Chiba University)

* Files: the two NOAA Level 1b formats, documented in the POD Guide (TIROS-N\~NOAA-14) and the NOAA KLM User's Guide (NOAA-15 onwards) from NCEI;
  the PDFs are downloaded in `D:\github\HRPT\doc`.
  - POD: GAC records are 3220 bytes (409 pixels, data from the 3rd record), LAC/HRPT 14800 bytes (2048 pixels).
  - KLM: GAC 4608 and LAC/HRPT/FRAC 15872 bytes (10-bit).
  - Every file in the folder is identified by its content (file size and record length, header fields, a 0 / 122-byte TBM / 512-byte prefix),
    so renamed files are read too.
  - The satellite comes from the dataset name inside the file (`NSS.HRPT.NN.…`), otherwise from the spacecraft ID in the header
    (POD and KLM use different numbers).
  - Chiba University files (processing block `B0000000`) are listed with the source Chiba. Chiba stores NOAA-18 in the POD format,
    and its header ID 7 means NOAA-9 in POD.
  - Compressed files `.gz` / `.bz2` / `.xz` (e.g. Chiba's `n1297121720.l1b.bz2`) need not be unpacked: the listing decompresses only the
    start of the file, and plotting decompresses the whole file into memory (no decompressed file is left on disk; a 70 MB .bz2 takes
    about 2\~3 s). The decompressed size of a .bz2 is not known in advance, so the number of scan lines is first taken from the header
    and replaced by the actual length when the file is read. Files whose inner extension is on the skip list (e.g. HSD `.DAT.bz2`) are not
    checked; when both the compressed and the uncompressed version of a file are present, only the uncompressed one is listed.
* Channels: AVHRR/3 as in AVHRR-NSMC. CH3A / CH3B follows the scan-line bit field; when a KLM satellite is stored in the POD format,
  it follows the sign of the channel-3 calibration slope. AVHRR/2 (NOAA-7, 9, 11, 12, 13, 14) has CH1\~CH5;
  AVHRR/1 (TIROS-N, NOAA-6, 8, 10) has CH1\~CH4.
* Visible calibration: reflectance = albedo / 100, not divided by cos(solar zenith angle).
  - KLM: the operational coefficients in the records (dual gain, updated by NOAA).
  - POD: the single slope in the records (mostly pre-launch values; NOAA-14 monthly from 1996/11).
  - KLM satellite stored in the POD format (or a KLM file without usable coefficients): the NOAA STAR in-orbit coefficients
    (see the visible calibration of AVHRR-L0 below), otherwise the pre-launch dual-gain coefficients of Appendix D.
* IR calibration: brightness temperature T = (T\* − A) / B.
  - KLM: N = a0 + a1·C + a2·C². The coefficients in the records include the space radiance and the nonlinearity correction;
    a2 is scaled by 10⁶ in format versions <= 2 and by 10⁷ for CH4 / CH5 in versions >= 3.
  - POD: the 1b coefficients are only a two-point linear calibration (space and blackbody), and the space radiance depends on the satellite
    and the period (0 or negative; NOAA-9 changed several times in 1986\~87). They are therefore recomputed with the KLM model:
    the linear position from the space and blackbody counts in the telemetry, the blackbody radiance from the 1b coefficients,
    and then Walton's nonlinearity correction. For NOAA-14 this is identical to the guide's quadratic; for the other satellites
    it differs from the guide's Ns = 0 correction tables by about 0.1\~0.4 K.
  - Station products (both KLM and POD formats; the Chiba NOAA-12 1b coefficients are 0.3\~0.7 K below the PRTs), IR coefficients that are
    constant over the pass (Chiba NOAA-17), and KLM satellites stored in the POD format (the Chiba NOAA-18 IR slopes are off by about
    3.5 times): calibrated from the PRT, blackbody and space counts following KLM Guide 7.1.2.4.
    Verified on CLASS NOAA-15/18/19: within ±0.05 K of the operational coefficients.
    One scan line in five carries the PRT reference reading; the guide says 0, but in practice it is often 1\~5 (never 0 on POD
    satellites), so a line whose three readings have a median < 20 is taken as the reference. Station data often have bit errors in
    single readings, so each line uses the median of its three readings, and each of the four PRTs is cleaned of outliers and
    smoothed before averaging (the blackbody temperature of the Chiba NOAA-17 / 18 files used to jump by several K; it is now smooth).
* Navigation: 51 tie points (LAC/HRPT pixels 25\~2025, GAC pixels 5\~405) interpolated in earth-central angle.
  Scan lines with invalid navigation, or navigation discontinuous with the neighbouring lines, are masked.
  LAC/HRPT station products (Chiba etc.) are navigated from the TLE when one is available (as in AVHRR-L0; the navigation inside the files
  is 4\~11 km off the coastlines); `[tle] station_l1b = false` in `Satima-PO.toml` keeps the navigation in the file.
  - GAC pixel n (0-based) is in fact the average of LAC samples 5n\~5n+3 (centre 5n+1.5), confirmed bit for bit against LAC / HRPT of
    the same orbit (NOAA-11, 15 and 19 alike), not 5n−2\~5n+1 (1-based, centre 5n+3.5) as written in the POD Guide.
  - GAC of NOAA-15 and later (KLM format) is also navigated from the TLE by default (`[tle] gac`): the navigation in CLASS GAC files uses
    the Guide's position and, checked against coastlines (4 orbits of NOAA-15/18/19 in 2006 and 2013), is shifted about 2 LAC pixels
    along the scan: 1.5\~2 km at nadir, 4\~9 km at the scan edges. With the TLE (the 1b times already include NOAA's clock correction)
    the median total displacement from the coastlines drops from 1.6\~4.8 km to 0.8\~1.3 km, better in all four orbits.
  - The navigation in CLASS LAC files is within about 0.5\~1 km of the coastlines, no worse than the TLE, and is kept.
  - GAC of NOAA-14 and earlier (POD format) keeps the navigation in the file: with the TLE, 3 of 5 NOAA-9/10/11 orbits were better,
    1 about the same and NOAA-11 1994 worse (3.5 vs 1.6 km). The older satellites have no fitted attitude parameters, and their time
    codes contain clock errors of about 0.5 s.
* Time: damaged time codes are replaced by the expected time. They are common at the start of Chiba files; CLASS files have
  occasional errors too, e.g. a day number of 19. Lines around data gaps are not flagged; scan-line numbers are unreliable at gaps
  and are not used.
* Merging sources: LAC, HRPT and FRAC of the same satellite have the same resolution and are merged into one image when
  selected together in the list (e.g. `[10,11]`); GAC forms its own group. Different sources of the same pass
  (CLASS LAC and station HRPT, CLASS and Chiba) are merged as follows:
  - Scan lines are aligned by time, then checked with the channel-4 counts: the same data should be almost bit-identical,
    and a time offset of a whole number of scan lines is corrected from the counts.
  - Each scan line uses the source with the lowest fraction of missing and spike pixels. The source that is best overall
    in the overlap is preferred; another source is used only when it is clearly better.
  - Missing or spike pixels in the chosen line are filled with good values from the other sources at the same position.
  - Example: the LAC (20:28–20:34) and HRPT (20:31–20:45) of Mitch (1998/10/26 NOAA-14) overlap by 903 lines with 99.94%
    identical counts; the merged image covers 1\~58N and the stripes at the start of the HRPT are replaced by the LAC.
    Synthetic tests: a 1-second time offset is aligned automatically, and 287 of 300 spikes in the primary source
    are filled from the other source.
* **Verification** (2026/11): all 30 sample files are read (NOAA-9\~19, GAC / LAC / HRPT, CLASS and Chiba).
  - Over warm ocean CH4 − CH5 is 1.3\~3.4 K, over cold cloud 0\~1.9 K.
  - Navigation and eye positions: the eyes of Haiyan (2013/11/07 GAC), Mitch (1998/10/26 NOAA-14) and Utor (2013/08/11 Chiba NOAA-18)
    match the best tracks, and the coastlines line up.
  - Bit-error speckle in station data (implausible split-window difference in about 10% of the pixels of the Chiba NOAA-17 file and
    about 2% of the NOAA-18 file; < 0.1% in CLASS files) and the stripes at the start and end of a pass are drawn as they are for now.
  - No samples: TIROS-N, NOAA-6/7/8/13, MetOp (NOAA 1b), FRAC.
  - Chiba `.l1b.bz2` (two NOAA-12 passes on 1997/12/17, NOAA-19 on 2014/10/07): identical to the decompressed files (navigation, time,
    calibration); the eye of Super Typhoon Paka (1997/12/17 21Z, 14.1N 140.7E) is clear. About 30% of the 2014 NOAA-19 scan lines are
    empty and some sections are very noisy; the L0 of the same pass is bit-for-bit the same, so this is a reception problem.
  - USGS EarthExplorer AVHRR Orbital Segments (M2M dataset `avhrr_orbseg`, 1992/04\~1999/09, not only North America):
    `ao14101797050456_012257.l1b` (NOAA-14 1997/10/17 05:04\~05:37, 33 continuous minutes) is POD with a 122-byte TBM and is read as is;
    Super Typhoon Ivan (05:21Z, 14.5N 130.6E) is complete (the Japanese station data of the same pass are broken near the typhoon,
    where the satellite was too low). It is listed with the source USGS: the file name is an EarthExplorer Entity ID (`AO` + 14 digits),
    or the file has a 122-byte TBM and the station code of its dataset name is `SF` (Sioux Falls; renamed files are recognized too).
    Chiba = station products such as processing block `B0000000` (a 122-byte TBM counts only when the file has no dataset name);
    everything else is CLASS.

### NOAA AVHRR HRPT raw frames (Level 0)

* Files: HRPT minor frames recorded directly by a receiving station, one frame per scan line (11090 10-bit words, each stored in 16 bits;
  little- or big-endian, detected automatically).
  - Uncompressed or `.xz` / `.gz` / `.bz2`; an uncompressed `.tar` can also be used as is (every file in it is listed, no need to unpack).
    Subfolders up to two levels below the data folder are searched too. A file present both in a `.tar` and in a folder is listed once.
  - Detected by the frame sync, not by the file name. The satellite comes from the spacecraft address in the ID word (AAPP's table,
    TIROS-N\~NOAA-19; addresses used by more than one satellite are resolved by year); `noaa18`, `n14` and the like in the path take precedence.
  - Raw frames carry no year: it is taken from a date in the path including the name of the data folder itself (`2003-02-04/`,
    `20130811.063140.noaa18.raw.xz`), otherwise from the modification time of the file (or tar member), with a reminder when drawing
    (copied or downloaded files often carry the current date).
  - Chiba University CEReS L0 (`20141007163202.n19.l0.bz2`, `n1297121720.gi.bz2`): 16-bit big-endian words after a 240-byte ANSI tape label
    (`vol1` + `hdr1` + `hdr2`, 80 bytes each), which is skipped. The year comes from the file name: a date followed directly by the time
    (`yyyymmddhhmmss`), or `n` + satellite number + `yymmddhh` (used only when none of the original forms matches, so paths that were
    parsed before give the same result); `n12…` also identifies the satellite. Bytes 13\~16 of vol1 hold the size of the whole file and give
    the number of frames and the end time of a .bz2 (ignored when they do not fit the frame length).
  - Samples: the three tars in `D:\github\L0` (2003/02/04 NOAA-14\~17, 2013/08/11 and 2013/11/07 NOAA-15/16/18/19; 42 passes).
* TLEs: raw frames carry no orbit data, so the satellite position is computed from TLEs (SGP4; needs the `sgp4` or `pyorbital` package).
  - TLEs are read from `[tle] dir` in `Satima-PO.toml` (default `tle/`, including subfolders and .zip) and from the `.tle` / `.txt` files in
    the data folder; the set with the epoch closest to the observation is used, with a warning beyond `[tle] max_age` days (default 5).
    There is also a warning when the three nearest sets disagree by more than 20 km (historical archives occasionally contain
    contradictory elements).
  - The CelesTrak historical archives of 1986/10\~1990/01 contain a batch of element sets whose second-derivative field on line 1 is
    the non-standard `0+0` (TIROS-N, NOAA-6\~11). Their epoch is late by TAI−UTC (23\~25 s), which puts the satellite about 150 km
    behind. Compared with standard-format sets within 3 days (about 2200 sets), all of them from 1986/10 to 1989/06 are late; from
    1989/07 most are correct and only a few days are still late. The epoch is corrected when the TLEs are read (always before 1989/07;
    after that only when a comparison with standard-format sets shows the offset), with a note when such a set is used. Checked with
    CLASS GAC of NOAA-9 / NOAA-10 against coastlines: after the correction the position agrees with the 1b navigation within 0.3 s.
  - TLEs are not shipped with the program: run `python tools/fetch_spacetrack_tle.py` to download them from Space-Track (free account;
    put the account and password in `.spacetrack` in your home folder (`identity = …` and `password = …`, or just the account and the
    password on two lines), or in the environment variables `SPACETRACK_IDENTITY` / `SPACETRACK_PASSWORD`). The files go to
    `tle/spacetrack/` (kept out of version control per the Space-Track terms of use). By default it downloads every year of TIROS-N\~NOAA-19
    from launch to end of operation (about 195 queries, 10 minutes); `--from` / `--to` or satellite names restrict it, and years already
    downloaded are skipped. For 1980\~2004 the CelesTrak historical archives also work (no account; put the zips from
    https://celestrak.org/NORAD/archives/ in `tle/`).
* Navigation: the same geometry as AAPP (geodetic nadir, scan plane perpendicular to the inertial velocity, 25 µs per sample, intersection
  with the WGS84 ellipsoid), computed at the 51 tie points and interpolated as in AVHRR-L1B, plus a roll, yaw and scan step per satellite
  (`avhrr_hrpt.NAV_PARAMS`).
  - The parameters are fitted to coastlines: the IR image (land colder than sea on winter nights, the opposite on summer days) is matched
    with Satima's 30-arc-second land/sea mask in 128×128 blocks, and the roll, yaw and step of each satellite are solved by least squares
    (with one time offset per pass to absorb clock and TLE errors). Data: 14 ascending and descending passes near Japan on 2003/02/04 and
    2013/11/07; the RMS residual drops from 0.9\~3.3 km to 0.3\~0.5 km.
  - Results (sign convention of this program: roll > 0 towards pixel 2048): NOAA-18 roll −0.18°, NOAA-19 yaw +0.33°, NOAA-15 yaw +0.18°,
    NOAA-16 yaw −0.13° with a step of 0.05396° (AAPP: 0.053955°), the others 0.05406\~0.05409° (AAPP derives 0.0540865° from the sampling
    rate); all satellites share a roll of about −0.03°. Without them the scan edges are off by 5\~10 km. They are of the same size as the
    constant attitude corrections in NOAA 1b headers (NOAA-18 roll 0.15°, NOAA-19 yaw 0.25°) and AAPP's default biases. NOAA-14 has only two
    damaged descending passes (roll −0.076°, yaw −0.056°). NOAA-12 is fitted on two Chiba descending passes of 1997/12/17: roll +0.295°,
    yaw +0.12° (AAPP lists roll −4.9 mrad with the opposite sign), residual from 5.8 km down to 0.6 km; a constant along-track offset of about
    −3\~−3.8 km remains (both passes are descending, so a clock error cannot be told from a north-south offset).
    Satellites without a fit use AAPP's step and a roll of −0.03°.
  - Nadir: the KLM Guide and AAPP both use the ellipsoid normal (geodetic nadir). Against the coastlines the north-south error is about −1 km
    with the geodetic nadir and −3.5 km with the geocentric one (it changes sign between ascending and descending passes, so it is separable
    from clock errors). NOAA's operational navigation from 2013 on also matches the geodetic nadir, while the 1998 CLASS 1b is closer to
    the geocentric one.
  - Independent check (2013/08/11 passes, not used in the fit): most blocks improve from 1\~5 km to within 1 km.
  - No clock correction: the raw time codes lack NOAA's clock correction, leaving a constant along-track offset. Against the CLASS GAC of
    2013/11/07, NOAA-18 runs 0.225 s fast, about 1.5 km along track (the 2013/08/11 coastlines show about −1.8 km); NOAA-19 0.05 s,
    NOAA-15 0.003 s.
  - The navigation inside the Chiba L1B files (same passes) against the coastlines: NOAA-12 off by 4.5\~6 km across track, NOAA-19 by
    8\~11 km at the scan edges (no yaw correction); the TLE navigation (with the parameters above) is within 0.2 km across track. AVHRR-L1B
    therefore also navigates station 1b files from the TLE by default (`[tle] station_l1b`).
* Time: damaged time codes are repaired as in AVHRR-L1B. These frames are treated as missing: fewer than 4 matching sync words, flagged as
  test signal in the KLM ID word, or a repeat of the previous frame (same time code and minor frame number; as in AAPP).
  Reception gaps (e.g. about 90 frames missing between 00:59:59 and 01:00:14 in the 2003/02/04 NOAA-17 pass) show up as a band without data.
* Repair while reading (`[hrpt] repair = true` in `Satima-PO.toml`, off by default): correction only, no estimated values (no predictions,
  no interpolation, missed scans are not filled).
  - Time codes: good ones are kept; damaged ones are placed between the good frames by bit distance (including inverted and ±3-bit
    slipped readings; `hrpt_repair.Timing`), so frames next to a reception gap are not misplaced (the normal method interpolates the
    median residual, which stretches damaged frames into the gap and makes it look narrower than it is); frames that cannot be placed
    are not used. A test-signal bit wrong in a single KLM frame no longer drops it (majority of the 11 surrounding frames).
  - Image (only the scan lines used for the map): dropped frames are realigned and bit errors are flipped back; values known to be wrong
    that cannot be restored (low-confidence bit repairs, segments that still disagree after realignment, spikes and bumps) become
    missing. Method and validation as `tools/repair_hrpt.py --strict` below.
  - Time: about 0.06 s per scan line for 2006/10/29 NOAA-15 (about 50 s for 1° around the eye, about 2 minutes for 7°×12°).
* Repairing reception errors into a new file: `python tools/repair_hrpt.py <raw frames> -o <folder> [--gac <CLASS GAC of the same orbit>]` writes repaired
  raw frames (into `<folder>/<observation date>/`, with the file time set to the observation time) that Satima reads as usual; the input is not changed.
  - Bit errors (one or two flipped bits, maximum a posteriori), dropped frames (realigned after whole-segment inversion and bit slips),
    the scan positions of damaged time codes, single-pixel spikes and 1\~2-pixel bumps (treated as real features when the companion
    channels deviate the same way).
  - With a GAC (KLM 10-bit): the GAC keeps one scan in three and averages the first 4 of every 5 samples, so it matches the HRPT bit for
    bit (time offset, starting sample and rounding are found automatically). It serves as time anchors, constrains the group sums, finds
    damaged segments and fills missed scans (GAC lines plus detail from the HRPT lines above and below, other scans interpolated; by
    default only scans next to an observation are filled).
  - `--strict`: correction only; values known to be wrong that cannot be restored become missing, no interpolation, no missed scans
    inserted. `--utc`: adds the clock offset found from the GAC to the time codes.
  - Validation (2006/10/29 NOAA-15, super typhoon Cimaron, CLASS GAC as the truth): correct values changed into wrong ones < 0.01%
    for CH1/2/4/5, about 0.05% for CH3B; in the noisy band near the eye (bit error rate up to about 1.4%) exact agreement with the GAC
    rises from 93.4% to 98.8% and differences >= 4 counts drop from 4.75% to 0.05%; for 13-scan gaps cut into real data, the CH4 RMS
    at the eye is 54 counts with interpolation only and 11 with the GAC. About 5\~8 minutes per pass.
  - Independent validation (three passes on 2013/11/07, parameters unchanged; repaired without the GAC and then compared with it, and
    NOAA-19 pixel by pixel with the full-resolution CLASS LAC): for the clean NOAA-18/19 passes correct values changed into wrong ones
    about 0.01% for CH3 and < 0.002% for the other channels (LAC pixel by pixel: CH3 0.002\~0.004%, others < 0.001%); in the
    low-elevation NOAA-15 pass with many errors (about 10% of the GAC groups wrong) 55\~85% are restored and 0.01\~0.07% are changed
    wrongly. The clock offsets found automatically (NOAA-19 −50, NOAA-18 −225, NOAA-15 −3 ms) agree with the coastline and GAC results above.
  - A warning is printed when there are unusually many spikes and bumps (> 0.5%): usually not reception errors (e.g. the scan slips of
    NOAA-14 on 2003/02/04, about 3.6%; ordinary passes < 0.1%; run `tools/fix_mirp_hrpt.py` first for NOAA-14), and the repair may not be appropriate.
* Calibration:
  - IR always from the PRT blackbody temperature and the blackbody and space counts (as above). PRT coefficients: KLM Appendix D from
    NOAA-15 on; pygac values for older satellites (the same as AAPP's avhcal.txt), verified on CLASS 1b (NOAA-9/10/11/14): the blackbody
    temperature agrees with that of the 1b coefficients at the blackbody counts to within ±0.012 K (median). The NOAA-14 band corrections
    (ν, A, B) of pygac and AAPP differ, but the brightness temperatures agree to within 0.01 K.
  - End to end: the 2013/11/07 raw frames averaged to GAC pixels (GAC pixel n = LAC samples 5n\~5n+3; counts differ by 0.25) compared with
    the operational calibration of the CLASS GAC: CH4 median difference −0.020 K for NOAA-18, −0.033 K for NOAA-19, −0.022 K for NOAA-15
    (5th\~95th percentile about ±0.15 K).
  - The Chiba L0 and L1B of the same pass have 100% identical counts. The NOAA-12 PRT coefficients are the same as in AAPP's avhcal.txt
    (and the same set verified on CLASS for NOAA-11/14); the blackbody temperature implied by the Chiba 1b coefficients is 0.3\~0.7 K
    lower (the brightness temperatures likewise, e.g. Paka's eye 21.9°C against 23.5°C from the PRTs), so AVHRR-L1B now calibrates POD
    station products from the PRTs as well. The L0 and L1B now agree exactly in navigation, IR and visible.
  - Visible: NOAA-16\~19 use the NOAA STAR in-orbit coefficients (F. Wu's vicarious calibration over the Libyan desert, one set per month;
    the files shipped with AAPP, in `conversion_table/AVHRR/`), taking the set whose Center date is closest to the observation. Coverage:
    NOAA-16 2003/05\~2014, NOAA-17 2004/02\~2010, NOAA-18 2005/10\~2017, NOAA-19 2009\~2017. More than 120 days before the first set,
    the coefficients are interpolated between the launch date (pre-launch values) and the first set; more than 400 days from any set, the
    pre-launch values are used. The difference is large: in 2013 the NOAA-18 CH2 is 24.5% above pre-launch and NOAA-16 CH2 32%.
    NOAA-15 and older satellites have no STAR coefficients and use pre-launch values (dual gain from Appendix D from NOAA-15 on,
    POD Guide Table 3.3.2-1 for older satellites), so their reflectances are low.
  - 3A / 3B: as in AAPP, from the channel-3 space counts (at least 5 of 10 samples < 100 for 3A, > 900 for 3B) when they agree with bit 0
    of the ID word (1 = 3A); lines that disagree or are undecided are interpolated from their neighbours, then an 11-line median is taken.
* Comparison with AAPP 8.15 (source in `D:\github\L0\AAPP_8.15.tgz`): the geodetic nadir, scan step, address table, repeated frames,
  3A/3B and STAR coefficients above come from AAPP. AAPP does not handle the displaced and repeated segments caused by AVHRR scan-motor
  jitter (next two items), and it times every scan line from the first one with the nominal 1/6 s.
* **Damage in the data itself** (2026/11 samples): in the 2003/02/04 passes about 2\~4% of the NOAA-15/16 pixels are
  displaced or repeated segments (identical runs of values appear in neighbouring frames at drifting positions, giving stair-like stripes);
  NOAA-17 and the 2013 files < 0.5% (NOAA-15 in 2013 about 3%). The pattern fits the MIRP re-sending old scan lines when the AVHRR scan
  motor jitters, not a decoding problem; it is drawn as is for now and can raise the reported eye temperature.
  NOAA-14 in 2003 is damaged far worse, but with a fixed structure that a tool can undo (next item).
* **NOAA-14 MIRP page slips** (2003; 2026/12 samples):
  - What is seen: on 2003/09/09 about half of every scan line is scrambled at 23:03Z (typhoon Maemi) and about 40% at 10:32Z, and about
    20% in the four 2003/02/04 passes. Sync words, time codes and telemetry are intact, and NOAA-15/16/17 from the same station on the
    same day are clean, so the damage is on board; `[hrpt] repair` and `repair_hrpt.py` cannot fix it.
  - Structure: judging from the damage, the image (10240 words) is split into 4096-word pages (page 0 = pixels 0\~818, page 1 =
    pixels 819\~1637, page 2 = the rest). A page may contain a "scrambled band" (the five channels out of order but still with a 5-word
    period). When the band starts at the top of the page, it is followed by this line's own data for that page, delayed by the band
    width (about 850 words = 170 pixels in page 1 at 23:03Z), so the image is displaced and the channels are rotated, and the end of
    the page is lost. When the band starts inside the page, it is followed by an exact copy of the start of the next scan line (page 0
    at 23:03Z), which has overwritten this line's data.
  - Repair into a new file: `python tools/fix_mirp_hrpt.py <raw frames> [...] -o <folder>`, with the same input and output rules as
    `repair_hrpt.py` (`--check` only reports). Delayed data are moved back into place; the bands and the lost and overwritten parts
    become missing (no interpolation); passes without this damage are not written. At 23:03Z 32% of the image words are moved back
    and 27% become missing (pixels 440\~818 and the last ~170 pixels of page 1); at 10:32Z 36% are moved back and 4% become missing.
    About 20 s per pass. The repaired file can still be read with `[hrpt] repair` for reception errors (400 lines at 23:03Z: 0.02% of
    the CH4 values changed, only 1 missing value filled); `repair_hrpt.py` on the result has not been checked.
  - Validation: after page 1 at 23:03Z is moved back, the coastline of the central Philippines matches (shift measured from the coastline
    169 pixels, model 170), and the eye of Maemi moves from 128.9°E to 127.2°E (23.5°N); after page 0 at 10:32Z is moved back, the
    edge of the (colder) land at night follows the coastline; the first pixel of each displaced run starts with the channel of the
    page's first word (CH2 in page 1, CH1 in page 0). Position uncertainty about ±1 pixel. Nine clean passes (NOAA-15/16/17 in 2003,
    NOAA-15/18/19 in 2013 and others) are all judged undamaged.

### Aqua / Terra MODIS Level 0 (MODIS-L0)

* Purpose: periods where the official L1 is missing but the L0 still exists (e.g. 2009/11/25 14:25\~16:20Z has no MYD01/02/03 in
  either C6.1 or C7, which contains the night pass over Typhoon Nida at peak intensity).
* Files: LAADS `allData/61/MYD00F/<year>/<doy>/` `MYD00F.AYYYYDDD.HHMM.*.001.PDS.bz2` (`.xz` in recent years; available since 2002;
  Earthdata account needed; Terra `MOD00F` since 2000); the `.000` file of the same name is the construction record and is not
  needed. Detected by packet content (APID 64); the satellite comes from the file name (`MOD` / `P042` = Terra, otherwise Aqua), so
  direct-broadcast PDS files also work. Granules close
  in time are chained into one segment (gaps are reported as "missing N").
* Products: thermal B20\~B36 (except B26; day and night); reflective B1\~B19 (including 13lo/13hi, 14lo/14hi) and B26 (day), as
  ρ·cosθs, with saturated and above-scaling-range pixels drawn at full brightness (as MODIS-L1B does with the official files). The
  band menu is laid out like the geostationary Products menu (grouped by type, name / wavelength / resolution / use aligned); the
  numbers are the MODIS band numbers, and 13 and 14 take `13lo`, `14hi` etc. (plain 13 or 14 = lo).
  True color (menu 0, 250 m, the same modes as MODIS-L1B: RGB / CORR / WV): B1 (250 m), B4, B3 (500 m) + solar zenith correction +
  CREFL + B1 ratio sharpening; the solar angles (pyorbital), sensor zenith and azimuth (from the satellite position and the ground
  point) and terrain heights (DEM) are computed here, within 0.02° and 9 m of MYD03. With the official latitudes, longitudes and
  angles the image is 98% identical to the MODIS-L1B true color of the official files (at most 1 gray level apart); with the L0's own
  navigation, Luzon in 2026 is 81% identical and 92% within 2 gray levels.
  Only the scans inside the map area are calibrated (the 1 km navigation is computed first to find them), so a chain of three
  granules only processes what is needed.
* Download: `python tools/fetch_laads.py -o <folder> <names or wildcards> ...` fetches L0 / L1B / MYD03 (C6.1 and C7) from LAADS;
  an Earthdata token is needed (https://urs.earthdata.nasa.gov -> Generate Token, saved in `.earthdata_token` in the home folder
  or the environment variable `EARTHDATA_TOKEN`; it is never printed); `--list` only lists the files and sizes (no token needed).
* Tables (`conversion_table/MODIS/`; `*.hdf`, `*.nc` and `dem/` are not version-controlled):
  - Calibration LUTs `MYD02_Emissive/Reflective/QA_LUTs.V*`: `python tools/fetch_modis_luts.py` downloads all three kinds (no
    account) and keeps older versions; `[modis] lut` in `Satima-PO.toml` picks one:
    | `lut` | Source | Matches | Size |
    |---|---|---|---|
    | `"C6.1"` (default) | MCST `V6.2.*.hdf` | the LAADS 061 L1B | 18 MB |
    | `"C7"` | MCST `V7.*.nc` | the LAADS 007 L1B (operational since 2025) | 55 MB |
    | `"OC"` | OB.DAAC `V6.2.1.*_OC*.hdf` | OCSSW `l1bgen_modisa` (ocean color) | 16 MB |
    A full version number also works (e.g. `"6.2.3.57"`). MCST keeps only the latest version, so the version an official file was
    made with (e.g. R436 from 2018) can no longer be downloaded, but the 2009 coefficients are unchanged in the new one (pixel-exact
    agreement). The `OC` LUTs' B1\~B4 RVS and detector coefficients and every band's m1 differ from the official L1B by 0.2\~4%.
  - `aqua_view_table.npz`, `terra_view_table.npz`: the view-vector tables (spacecraft body frame, nominal attitude) and a global 1°
    geoid, shipped with the program; built with `tools/build_modis_view_table.py` from official MYD03 (Aqua: 2006, 2009 x2,
    2026 x2) / MOD03 (Terra: 2009 x2) granules. The LUTs are `MYD02_*` (Aqua) and `MOD02_*` (Terra); `tools/fetch_modis_luts.py`
    fetches both satellites (`--sat terra` for Terra only; the OB.DAAC Terra LUTs get `_OC` added to their names), and `[modis] lut`
    applies to both.
  - DEM (optional) `dem/dem30ARC_*.hdf`: the SDP Toolkit 30″ DEM used by the official MODIS geolocation (heights above the geoid).
    `python tools/fetch_modis_dem.py` downloads `E60N90` by default (60°E\~180°, 0\~90°N: East Asia and the NW Pacific, 194 MB);
    `--list` shows all 6 tiles (654 MB in total). `[modis] terrain = false` turns the terrain correction off.
  - TLEs: as AVHRR-L0; name Aqua / Terra explicitly: `python tools/fetch_spacetrack_tle.py AQUA TERRA --from 2009 --to 2009`.
* Decoding and calibration: ported from NASA OCSSW (V2026.6) MODIS L1A (`l1agen_modis`) and L1B (Aqua `l1bgen_modisa`, Terra
  `l1bgen_modist`, C6.1). Packets and telemetry are the same for both satellites; Terra differs in the engineering coefficients (PFM:
  blackbody thermistors, focal planes, mirror / cavity / instrument temperatures), the B32\~B36 PC crosstalk (the dn of the same B31
  detector, offset by the PC_XT frames, times a coefficient is subtracted) and the SWIR out-of-band correction using B28 (Aqua: B25,
  per the LUT).
  - Thermal IR: the 12 blackbody thermistors, scan mirror, cavity and instrument temperatures are decoded from the engineering
    packets; b1 is computed per scan from the blackbody and averaged over 40 scans on each side with the same mirror side (adjacent
    granules in the data folder are used too, as in the official processing); a0, a2, RVS, emissivities, RSRs and dead detectors
    come from the LUTs; when the Moon is in the space-view port the lowest-N frames are averaged (Moon position from a low-precision
    ephemeris, 0.03\~0.04° from the MYD03 Moon Vector). Brightness temperatures are converted as in MODIS-L1B (OCSSW tcs/tci).
  - Thermal electronic crosstalk (MCST L1B 6.2.3 and later): the EV and blackbody dn of B27\~B30 (PV LWIR) are corrected with a
    quadratic in the dn of every detector of the other bands (the algorithm of the OCSSW Terra L1B; the C6.1 LUTs have non-zero
    coefficients only from 2022, C7 for the whole mission); C7 also has an MWIR crosstalk whose receiving detectors come from the LUT:
    on Aqua detector 1 of B20 and B22\~B25 each receives from one detector of one band; on Terra detector 8 of B22 and detectors 1 and
    10 of B23 receive from every detector of B20 and B23\~B26, and detector 1 of B24 from detector 10 of B26. The sending EV frame is
    offset between bands: PV LWIR (B27\~B30) -5, -8, -11, -14 (as Terra), MWIR (B20\~B26) 2, 0, 7, 9, -10, -12, -7 (fitted to the
    official C7 with the 4 receiving detectors of Terra on 2009/11/25 00:50; holds for Aqua in 2009 and 2026; the former 0, 0, 5, 7,
    -10, -14, -7 came from a one-band-at-a-time search stuck in a local minimum and left Aqua B25 1.2 steps off). Sending values beyond
    the 1354 frames: the Aqua C6.1 (6.2.3) and the C7 of both satellites use the mean of the 3 edge frames on that side (inverted from
    the official Terra C7 radiances: the value is the same for every frame past the edge, regardless of the offset; applies to the
    PV LWIR, MWIR and PC crosstalk), and the Terra C6.1 (6.2.2, as OCSSW `l1bgen_modist`) skips the correction. With the `OC` LUTs
    Aqua gets neither crosstalk correction (OCSSW `l1bgen_modisa` has none).
  - Reflective: ρ·cosθs = m0 + dn*·m1·d² with instrument and focal-plane temperature corrections, time-dependent m1 and RVS, the
    band-25 out-of-band correction for B5\~B7 and B26, and the B5-to-B26 crosstalk correction (subtracted from the L1B scaled
    integers using B5 aggregated to 1 km); all L1B fill rules (saturation, above/below the scaling range, dead detectors, dead
    subframes) are followed. Only day scans have values.
* Navigation: TLE (SGP4) + the view table, intersected with the WGS84 ellipsoid raised to the geoid; with the DEM, the first
  intersection with the terrain is found by stepping down the line of sight (as the official `GEO_terrain_correct`). Aqua L0 carries
  no ephemeris or attitude (the S/C ancillary fields are all zero), so the attitude is taken as nominal. The TLE lags the official
  ephemeris along track: Aqua by about 0.07\~0.2 s (0.15 s added by default), Terra by 0.035 and 0.135 s on the two 2009/11/25
  passes (0.085 s by default); when an official M?D03 (C6.1 or C7) of the same pass (within 60 minutes) is in the data folder, its
  ephemeris is used to fit the bias instead. Besides that, the TLE is off by about 0.1\~0.2 km
  radially and cross-track, which changes by 0.1 km within one 5-minute granule, so correcting it from a neighboring granule's MYD03
  is unreliable; only the along-track time is corrected.
  - Leave-one-out check of the view table (built from 4 granules, tested on the 5th): with the official ephemeris and attitude,
    14\~49 m mean over sea and 19\~63 m over high mountains (>1500 m) with the terrain correction; with TLEs, about 0.15\~0.19 km over
    sea in 2009 and 0.04 km in 2026; in 2006 the high mountains improve from 1.17 km to 0.14 km with the terrain correction.
    Terra (two granules checked against each other): 0.03 km over sea with the official ephemeris, 0.15\~0.23 km with TLEs.
* Validation (`python tests/validate_modis_l0.py <MYD00F> <folder with official files> [--bands ...] [--lut C6.1|C7|OC]`; with
  `--lut C7` the C7 `.007.nc` files are compared; L0 and official scans are aligned by time):
  - C6.1 (2009/11/25 16:25 night, 03:55 day): all packet checksums good, EV times and mirror sides equal to MYD03; the 16 thermal
    bands agree with brightness-temperature RMS ≤ 0.005 K (B21: the quantization step of the official product); the 22 reflective
    bands differ from the official values by 0.29 quantization steps RMS (= rounding only), and **the fill codes are 100%
    identical**; Satima images made with the official latitudes and longitudes are 99.7\~100% identical to the MODIS-L1B images of
    the official files.
  - C7 (the same two granules): the 22 reflective bands again differ by rounding only. In C7 the dn** upper limit is
    dn_star_Max / (minimum RVS) (derived from the official scales and offsets, error < 3e-7), so the scaling range and the
    saturation / above-maximum flags differ from C6.1; pixels exactly at the saturation threshold (0\~100 per band, < 0.0005%) are
    not always flagged the same as in the official file. Thermal RMS ≤ 0.006 K (with the MWIR crosstalk B20 goes from 0.041 to
    0.0035 K; with the corrected MWIR offsets B25 goes from 1.2 to 0.29 steps).
  - 2026/02/12 06:45 (C6.1 and C7): thermal ≤ 0.007 K (B27 and B30 were 0.02\~0.03 K; with the 3-edge-frame mean they are 0.004 and
    0.005 K in C7, 0.004 and 0.007 K in C6.1). The reflective bands differ by 0.4\~3 quantization steps: the official files were
    made in near real time with the early-February LUTs, and MCST later updated m1 / RVS for that period; the old LUTs can no longer
    be downloaded. Navigation with the MYD03-fitted TLE bias: 0.042 km over sea and 0.036 km over land (including the mountains of
    Taiwan, with the terrain correction).
  - Terra C6.1 (2009/11/25 13:15 night, 00:50 day; LUT V6.2.2.135): the 22 reflective bands differ by 0.289 quantization steps RMS
    with 100% identical fill codes (the B28 SWIR correction and the B26 crosstalk included); B20\~B36 match to rounding in the middle
    scans (the PC crosstalk takes B33 from 37 to 0.29 steps and B34 from 100 to 0.29). The Nida eye at 13:19Z: 22.580 °C from L0,
    22.581 °C official; 99% of the band 31 image pixels are identical.
  - Terra C7 (the same two granules; LUT V7.0.20.20): the 22 reflective bands differ by rounding only with 100% identical fill codes;
    B20\~B36 are all at 0.289 steps in the middle 50 scans (rounding only, including the MWIR and PC crosstalk and the scan-edge
    frames), and the valid pixels of L0 and the official file are identical. In kelvin the night B20\~B23 show 0.14\~0.25 K (so does
    C6.1): the 3.7\~4.5 µm radiance of the cold typhoon tops is tiny, so one quantization step is a large temperature, not a
    calibration difference.

### ADEOS-II GLI (GLI-L1B)

* Verified with orbit 352 on 2003/09/13 (Hurricane Isabel; two 1 km scenes and one 250 m scene); samples in `D:\github\ADEOS-2`.
* Data values: the low 13 bits are the DN, 0xC000 is missing, the top bit marks saturation. Dual-gain channels (ch4, 5, 7, 8) are in high
  gain when DN >= 4096 (L = (DN − 4096) × gsys[high]), otherwise in normal gain (L = DN × gsys[normal]); the decoding follows JAXA's
  sample program glismap_v24.f. In this scene about 60% of the pixels (sea) are in high gain and the clouds in normal gain, with
  cloud-top reflectances of 0.95\~0.98.
* The high-gain-only ocean color channels (2, 3, 6, 9\~12, 14, 16, 18) are almost entirely saturated over clouds (60\~98%) and are not
  listed. The 250 m ch22 (0.66 µm) saturates at a reflectance of about 0.3 (20% of the pixels in this scene): single-channel images
  show it at full brightness, and the true color replaces it by the largest unsaturated channel of the same pixel (clouds stay white;
  thin cyan trails remain on the right edge of clouds because the detectors recover slowly after saturation).
* Reflectance = π L d² / F0, with F0 the GLI calibration team's spectral-response-weighted Thuillier 2002 values (gli_f0.html).
* Brightness temperature: JAXA's table gli_t2rfl_ABmean.dat fitted as T = A + B·T*(λ), errors < 0.01 K above 200 K. The JAXA EORC site
  is under maintenance; these files come from the Internet Archive (2004\~2005 snapshots of suzaku.eorc.jaxa.jp/GLI/cal/res/). A
  rectangular-band approximation would be off by 0.2\~0.7 K. Isabel eye temperature (10.8 µm) 19.0 °C.
* Navigation: bilinear interpolation of the block points (every 12 pixels / lines; the affine coefficients in the file are exactly the
  bilinear form through the block corners). Against the simultaneous AMSR the eye center agrees within 0.7\~2 km east-west (AMSR after
  correction).

### TRMM VIRS (VIRS-L1B)

* Verified with the V7 (HDF4), V07A (HDF5) and V08A (netCDF-4) files of orbit 51018 on 2006/10/29 (Cimaron); samples in
  `D:\github\TRMM`.
* V07 / V08: Tb and reflectance are used directly (the reflectance is divided by cos(solar zenith angle) and is multiplied back to the
  same definition as AVHRR and the others).
* V7 has radiances only. They are identical to those of V07A (ratio 1.00000), so the relation between radiance and Tb in the V07A file
  was fitted as T = A + B·T*(λ) (CH3 0.003 K, CH4 / CH5 0.0002 K); the reflectance uses π / E0 factors (about 1e-5 from V07A).
  The Cimaron eye temperature is 24.52 °C in both formats; the navigation differs by about 0.4 km (V07 updated the navigation).

### Landsat (LANDSAT-L1)

* Validated with Typhoon Zeb from Landsat-5 TM on 1998/10/13 (path 112, rows 049 / 050, 01:31Z) and Typhoon Noul from Landsat-8 OLI/TIRS
  on 2015/05/10 (path 115, rows 048 / 049, 02:09Z), plus Jelawat from Landsat-7 ETM+ on 2000/08/10 (117/040, 02:10Z), Nora from Landsat-1 MSS
  on 1973/10/08 (125/047, 01:49Z) and Kit from Landsat-4 MSS on 1985/08/07 (111/039–040, 01:06Z, a clear eye); samples in
  `D:\github\Satima\data\landsat` (Collection 1 from the Google Cloud public dataset `gcp-public-data-landsat`, no login; the USGS Collection 2
  needs a USGS account and is downloaded from EarthExplorer). The ETM+ / MSS cases were found by querying the USGS STAC day by day along IBTrACS
  tracks for scenes containing the storm center (only 6 scenes for ETM+ with a working SLC, 1999–2003; 37 for MSS, 1972–1992). There is no Landsat 9
  sample (C2 only, login required); its MTL is the same as Landsat 8, so it should read as is.
* Files: one set per scene, `<product ID>_MTL.txt` + one `_B<n>.TIF` per band, in the data directory or one subfolder below it; EarthExplorer
  `.tar` bundles (C2) and old C1 `.tar.gz` / `.tgz` bundles need not be extracted (self-made tar / tar.gz files give pixel-identical output). A `.tar.gz`
  is decompressed from the start for every band read: one Noul scene (worst case, MTL stored last) takes 60 s for pan-sharpened true color vs 48 s
  extracted, so extract bundles you use often. When a scene exists as both C1 and C2 the newer product is used.
* C1 vs C2: the same file layout, and for the same scene the calibration coefficients, projection, corners and time are identical (LT05 112/049
  compared); the differences are the MTL group names (C2 adds a `LEVEL1_` prefix; the reader only looks at key names), the quality bands
  (C1 `BQA`, C2 `QA_PIXEL` / `QA_RADSAT`), the per-pixel angle bands in C2, and the C2 re-registration to the Sentinel-2 reference. Both
  GeoTIFFs are tagged as pixel centers and give the same grid.
* Calibration: reflectance = REFLECTANCE_MULT × Q + REFLECTANCE_ADD (TOA, Sun–Earth distance included, not divided by cos); brightness temperature
  = K2 / ln(K1 / L + 1). Q = 0 is fill and Q = QUANTIZE_CAL_MAX is saturation (the fraction of 65535 in OLI matches the BQA saturation flags).
* Saturation: TM was designed for land and saturates almost everywhere over cloud (reflectance B1 0.31, B2 0.65, B3 0.55, B4 0.67, B5 0.45, B7 0.63);
  in Zeb's 112/049 scene B1 is 100%, B2 96%, B3 99% and B4 93% saturated, and only B5 (0.3%), B7 and B6 show cloud texture. Single bands follow
  `[landsat] saturation` (drawn brightest by default); true color fills from the largest unsaturated channel and is white where all three saturate.
  The TM B6 floor (Q = 1) is about −70 °C; the fraction of pixels at the floor is printed (0.02% for Zeb). OLI reaches reflectance 1.21 and rarely saturates.
* ETM+: the visible / NIR gains are scheduled by region (`GAIN_BAND_n` in the MTL). Jelawat's B1–B3 are high gain (saturation reflectance 0.30–0.34)
  and 99% saturated over cloud, so true color is almost white (only low cloud remains); the low-gain B4 (0.73) and B8 (0.60) are still 74% and 92%
  saturated, so use B5, B7 or B6 for clouds. Thermal: menu 6 = low gain B6L (Q = 2 to 255 is −134 to 74 °C; Q = 1 is zero radiance and treated as
  missing), 62 = high gain B6H (−33 to 49 °C); 89% of Jelawat's B6H is at the −33.1 °C floor and a hint to use 6 is printed. Both give an eye
  temperature of 11.6 °C. The pan band is 15741 × 14161 = 2n − 1 of the 30 m grid with coinciding (0, 0) centers, so pan sharpening works.
* MSS: only green, red and two NIR bands (B4–B7 on Landsat 1–3, B1–B4 on Landsat 4/5; menu number = band number), no true color. The detectors
  (6 lines per scan) have different gains, so after calibration a saturated raw value is not necessarily Q = 255 and it drifts by a few Q along
  track: Kit's B3 saturates at both 241 and 255 (the same detector becomes 240 late in the scene), Nora's B7 sits at 211–212 (no 255 at all,
  203–210 in the south), B6 at 208 and B4 at 239. Looking only at Q = 255, "drawn brightest" turns into black-and-white stripes along the scan lines,
  so for MSS everything within 8 Q of the lowest saturation spike in the scene histogram (> 0.2% and > 4× the mean of the previous 6 values) counts
  as saturated (what gets included besides is bright cloud only a few % darker), and the threshold is printed. TM and ETM+ histograms have no such
  spikes (they saturate at 255) and are unaffected (Zeb, Jelawat and Noul outputs are pixel-identical to before).
  Kit's rows 039 and 040 are in UTM zones 53 and 52 (converted point by point); in the overlap the two scenes differ by about 360 m along track
  (6 pixels of 60 m; L1GS uses predicted ephemeris and each scene is navigated separately), whereas adjacent TM and OLI scenes are identical there.
* Navigation: the UTM grid is converted to latitude / longitude with pyproj; the four corners agree with the MTL corner coordinates within 0.7 m
  (the MTL has 5 decimals; TM, ETM+, OLI and MSS alike). Fully cloudy scenes (L1GS / L1GT) have no ground control and only systematic navigation.
* Joining and sampling: adjacent scenes of one pass form one segment (one listing row). Points are taken on the first scene's UTM grid at a spacing
  of about "long side of the map / [image] max_size" (at most the native resolution; coarser if the grid would exceed 25 million points), each scene
  is sampled by nearest neighbour, and the earlier scene is used where scenes overlap; scenes in another UTM zone are converted point by point.
  Zeb's eye lies right on the row 049 / 050 boundary and the join shows no seam. Only scenes intersecting the map are read.
* Time: each scene's SCENE_CENTER_TIME, shifted by the latitude difference (about 16.5 s per degree); the Zeb eye time 01:31:22 agrees from both scenes.
* True color: TM / ETM+ R = 3, G = 2, B = 1; OLI R = 4, G = 3, B = 2. In RGB mode OLI clouds look slightly pink: over cold cloud tops green/red = 0.980
  and green/blue = 0.955, matching 0.987 and 0.947 from the ozone transmittance (ozone above high cloud tops absorbs green); CORR / WV are neutral
  gray after correction. The solar zenith angle is computed per point with the NOAA simplified formula, within 0.01° (L7), 0.05° (L8), 0.08° (L4),
  0.28° (L5) and 0.31° (L1) of the MTL scene center.
* True color CLOUD mode (for typhoon inner cores / eyewalls): corrected like CORR, then reflectance 0 to `[landsat] cloud_white` (default 1.3)
  mapped linearly from black to white. CIRA (CORR) is a logarithmic stretch that squeezes thick cloud of 0.8–1.2 into 0.78–0.87 (a flat light
  gray); Worldview is already 0.93 at 0.8 and white above 1.1; RGB clips at 1. Sun-facing thick cloud at 30 m often exceeds 1 after dividing by cos:
  green P99.9 is 1.30 at 5–12 km and 1.31 at 12–21 km from the Noul eye (1 km imagery averages this out). Pure-white fraction around the Noul eye
  (radius 0.2°): RGB 20%, WV 36%, CORR 0% but with brightness only between 185 and 208, CLOUD 0% with a median of 184 and P10 of 122.
* There is no official correction for TM / ETM+ saturation: USGS only flags it (C1 BQA bits 2–3 give the number of saturated bands, C2 QA_RADSAT
  flags each band) and recommends masking; pixels next to DN 255 may also be affected. Zeb's CDO is Q = 255 in B1–B3 (not measured), so it is white
  in every mode (the CLOUD mode is still 97–98% pure white for Zeb and Jelawat; only low cloud in the eye has texture). Estimating from unsaturated
  bands is not reliable either: over thick cloud in Noul (OLI, unsaturated) green correlates only 0.19 with SWIR B6 (1.61 µm, like TM B5; ratio
  varies by 47%) and 0.75 in texture; NIR B5 (0.86 µm) correlates 0.97, but the TM NIR B4 is 93% saturated over Zeb's CDO. Use B5, B7 or B6 single
  bands for TM / ETM+ cloud-top texture.
* Partly saturated pixels: the saturated channels are filled in the corrected (Rayleigh / ozone) space with the largest unsaturated channel, then
  converted back to TOA, so they come out neutral after correction. Filling directly in TOA left blue too low after correction (blue has the largest
  Rayleigh path reflectance): Zeb cloud with only B1 saturated had B/G = 0.935 (olive eyewall shadows), against 1.05–1.17 for unsaturated cloud in the
  same area and 1.00–1.05 for mid-brightness cloud in Noul (OLI); now 1.000. The RGB mode TOA therefore keeps the Rayleigh blue.
* Where all three channels are saturated (`[landsat] tc_saturated`): `"white"` drawn brightest (default); `"gray"` gray ramping inward from the
  saturation value to 0.99 (the median of the simulated TM saturation area in Noul); `"swir"` the gray adjusted by SWIR2 relative to its 30 km mean
  within the saturated area, taking the cloud-top light and shade from B7 (2.2 µm, 30 m, unsaturated over cloud). The last two are not measurements
  and add `-SATGRAY` / `-SATSWIR` to the title and file name; the brightness never drops below the saturation value. Nothing is filled or labeled when
  fewer than 0.1% of the pixels are saturated in all three channels (0.012% in the Noul OLI eyewall). Validation on Noul with simulated TM
  saturation (95% of the area; fit on the west half, verify on the east half):
  - Regression gives a tiny gain (SWIR2 texture γ = 0.06): the correlation is only about 0.5, so regression flattens the texture and the image
    is almost a flat gray.
  - `"swir"` therefore matches the standard deviation (texture as strong as in visible light): where SWIR2 is brighter than its mean the gray is
    multiplied by (ratio)^0.48. Correlation 0.41, texture correlation below 330 m 0.48, error 0.048 (0.045 for `"gray"`). The per-pixel error is
    larger than the gray, but the cloud-top detail is visible.
  - Where SWIR2 is darker than its mean only the part above the saturation value is scaled, with 0.75 times the slope (the darker, the closer to
    the saturation value, but the texture stays). Multiple scattering fills visible shadows, so they are shallower than in SWIR2 (SWIR2 shadows
    reach 0.4 times the mean); with (ratio)^0.48 on both sides the dark parts were pushed down to the saturation value as flat gray patches
    (2.7% of the Zeb eye area), and the Noul SWIR2-dark pixels (ratio < 0.74) had a median of 0.80 against 0.86 measured. Now 0.5% in Zeb,
    0.864 in Noul, error in the dark parts 0.088 → 0.056.
  - SWIR2 light and shade above 30 km mostly reflects ice particle size (large crystals absorb more), not illumination: with the median of the
    whole area as reference the Noul correlation is 0.33 and large parts of Zeb's outer eyewall slope (large crystals) fall below the saturation
    value. Keeping only texture below 9 km leaves a dark ring outside the eyewall.
  - SWIR1 (B5) makes the eyewall too bright (correlation 0.15); thermal (B6) texture does not match (0.20–0.40, and TM quantization is coarse).
  - Within 30 km SWIR2 also varies with phase and particle size: Zeb's inner eyewall on the west side (B6 −30 to −5 °C, facing the morning sun,
    so in reality very bright) has SWIR2 of only 0.17–0.19, darker than the ice cloud top outside (−55 °C, 0.24) and the low water cloud in the
    eye (above +10 °C, 0.26–0.34), so it is drawn as a darker smooth gray band. Removing the SWIR2 dependence on B6 brightness temperature made
    things worse (Noul correlation 0.41 → 0.30), and SWIR1 / SWIR2 combinations did not help either; no fix for now.
  - Unsaturated areas such as the shaded side of the eyewall are measurements; their smooth gray is real (the same in `"white"`).
* True color CLOUD-SWIR mode (mode 5; for typhoons whose visible bands saturate in TM / ETM+): thick cloud is drawn from SWIR in gray
  (linear 0 to `cloud_white`) instead of visible light, while sea, thin cloud and cloud shadow keep the RGB mode, so the cloud is gray-white and the
  sea blue. The cloud brightness is not a visible measurement, but there are no hard saturation edges or false gray bands.
  - Thick-cloud weight = SWIR1 / cos ramping over 0.06–0.20 × the maximum corrected visible reflectance ramping over 0.4·hi to hi
    (hi = min(corrected visible saturation value, 0.7); pixels saturated in all three channels or in SWIR1 count as very bright). With visible light
    alone the thin cloud on the eye floor counts as thick and gets mixed with gray, and the sea is no longer blue; the thresholds follow the
    saturation value because ETM+ high gain saturates at only about 0.40 (fixed 0.3–0.7 thresholds gave Jelawat hard edges at the saturation boundary).
  - Phase: TM B5 (SWIR1) is about 0.28 for ice cloud and hardly changes below −16 °C; water cloud is 0.41–0.55, and TM B5 saturates at 0.45,
    so B5 alone made the warm cloud in the eye pure white. B7 (SWIR2) is 0.24 for ice, drops to 0.17–0.20 at −30 to −5 °C, and is 0.26–0.40 for
    water (not saturated in TM). The mode therefore switches smoothly on the thermal brightness temperature (TM B6, ETM+ B6 low gain, OLI B10)
    between −10 and 2 °C: SWIR1 when cold, SWIR2 when warm. Each is divided by its median over thick cloud (ice: below −20 °C and unsaturated;
    water: above 2 °C; with fewer than 2000 pixels 0.28 for ice and ice × 1.12 for water), multiplied by 0.99, and above 1.0 approaches
    `cloud_white` through tanh. Where SWIR1 is saturated SWIR2 is used. OLI without TIRS uses SWIR1 throughout (warm cloud too bright).
  - Sea: the RGB mode TOA (0–1) is lifted where the luminance l < 0.35 by f(l) = l + l·(0.35 − l)²/0.35², and the saturation is multiplied by 1.8
    where l < 0.12, easing back to 1 at 0.35. The lift is monotonic (any factor below 3), so cloud edges are never darker than the sea (an earlier
    non-monotonic version left a dark rim around clouds).
  - The title and file name say `CLOUD-SWIR` without `-SAT…`; `[landsat] tc_saturated` does not affect this mode. Pixels without SWIR are
    not drawn (TM band edges differ by several km; falling back to RGB left a white strip of saturated cloud along the scene edge).
  - Limitation: ice-cloud SWIR also depends on crystal size, so with one median for the whole area the large-scale light and shade is not all
    illumination. A −65 °C cold cloud top in Jelawat (with concentric gravity-wave ripples) has B5/cos of only 0.23 against 0.37 for the
    surrounding −43 °C cloud (median 0.277), so the former is drawn gray (about 0.8) and the latter almost white; the visible bands are
    saturated everywhere there, so neither can be checked. The medians and the share of thick cloud at ≥ 95% white are printed
    (Zeb eye 3.0%, Jelawat 1° 9.9%, Noul 1° 1.0%).
* Pan sharpening (ETM+, OLI; `[landsat] pansharpen`, on by default): when the map is small enough for a 15 m grid within 25 million points
  (about 75 km square) and the output is finer than 30 m, points are taken on the B8 grid. In USGS products the pan (0, 0) and 30 m (0, 0) pixel
  centers coincide (pan 15201 × 15501 = 2n − 1 of the 30 m 7601 × 7751), so R/G/B are filled for saturation, upsampled bilinearly to 15 m (even points
  = 30 m pixel centers) and multiplied by B8 / low-passed B8 (B8 reduced to 30 m with [¼, ½, ¼] weights = the mean over a 30 m pixel, then upsampled
  the same way); the ratio is limited to 0–1.5 (as in MODIS true color) and is not applied where B8 is fill or saturated.
  Noul eye (radius 0.2°, 2951 × 2837 points, 48 s): at broken-cloud edges inside the eye the high-frequency (Laplacian) standard deviation goes from
  0.0028 (bilinear) to 0.0058 (sharpened; B8 itself 0.0054), correlating 0.78 with the B8 high frequencies; the ratio P1–P99 is 0.92–1.07 (never at the
  limit); reducing the result back to 30 m differs from the original by a median 0.002%. The row 048 / 049 boundary joins as well. The pan band differs
  from R/G/B (OLI 0.50–0.68 µm has no blue; ETM+ 0.52–0.90 µm includes NIR), but the ratio only carries local texture, so cloud and sea are unaffected
  and vegetation edges on land may show slight halos.
* Eye temperature: Zeb (TM B6) 27.9 °C, Noul (TIRS B10) 22.3 °C.

### GOSAT / GOSAT-2 TANSO-CAI (CAI-L1B)

* Verified with CAI-2 L1B (V0320, V0313) of Dorian on 2019/09/01 (GOSAT-2 path 062, frames 016 / 017, 18:13\~18:18Z, eye over Abaco)
  and Milton on 2024/10/07 (path 065, frames 016 / 017, 19:02\~19:08Z); samples in `D:\github\Satima\data`, about 470 MB per frame.
  There is no sample of the first GOSAT's CAI: that part follows Table 6.1-2 of the NIES GOSAT Product Format Descriptions and was only
  run on synthetic files built with that structure. CAI L1B+ (`TRBP`, map-projected) is not supported.
* Menu number = band number. CAI-2 forward view (20° forward) B1\~B5 = 0.340, 0.441, 0.672, 0.864, 1.626 µm, backward view (20° backward)
  B6\~B10 = 0.378, 0.546, 0.672, 0.864, 1.626 µm (center wavelengths weighted by the NIES spectral response functions). The forward and
  backward views are two separate images, each with its own lat/lon and line times; the forward view sees a point about 65 s earlier.
  Pixel spacing is 0.46 km at nadir and 0.58 km at the edge, swath about 1020 km; B5 / B10 are 1 km bands (stored on the same grid).
  CAI: band 1\~4 = 0.380, 0.674, 0.870 µm (500 m) and 1.60 µm (1.5 km, registered to the band 3 grid by nearest neighbor in the product).
* Reflectance = π L d² / F0 (**not divided by cos(solar zenith)**, as for GLI and AVHRR) with the per-line solarDistance in the file.
  The CAI-2 F0 were checked by weighting ASTM E-490 with the NIES spectral responses (CAI-2_Response_function.xlsx): within 0.3% of the
  original script. The CAI F0 are those of the original script (no spectral response to check them).
* **CAI-2 degradation correction**: the L1B radiance is multiplied by the NIES coefficient (vicarious calibration at Railroad Valley,
  cross-calibration and lunar calibration; CAI-2_Sensitivity_degradation_factors.xlsx, updated every April and October; the program has the
  2025/10/01 version):
  CalCoef(t) = 1 / (β + Σ αᵢ (tᵢ − tᵢ₋₁) + α_N (t − t_N−1)), t = days since 2018/10/29 (launch).
  The scaling_factor of the table is β (0.88\~1.11). The formula in the table reads 1 / (1 + β + …), which taken literally gives coefficients
  of about 0.5 and turns the 869 nm reflectance (divided by cos) of Dorian's deep convection from 0.90 into 0.46; with β as the whole
  constant term B4 and B9 (same wavelength, forward and backward) both become 0.96, and the UV B1 of 2019 (raw 0.93) and 2024 (raw 0.79,
  degraded) become 0.91 and 0.95, so the latter reading is used. Dorian: B2 ×0.906, B3 ×1.002, B4 ×1.067, B9 ×1.059.
  Dates after the last date of the table extrapolate the last slope and print a note; update `CAI2_DEGRADATION` when a new table is
  released. CAI has no degradation correction.
* **Saturation**: in saturationFlag_FWD / _BWD Bit7 = the first band of the view (B1 / B6) … Bit3 = the fifth (B5 / B10), as in the NIES
  format document (the attribute in the file says Bit0 = Band 1, which is wrong: Bit0\~2 are always 0). The visible bands saturate a lot
  over cloud: in one Dorian frame B1 14%, B2 24%, B3 25%, B6 23%, B7 19%, B8 26%, and B3 98% in a 4° box around the center; B4 / B9 (0.864)
  and B5 / B10 hardly saturate (B9 0.03%), so **use B4 / B9 for typhoons** (a note is printed above 30%). The values of saturated pixels
  depend on the detector (B3 radiance 232\~412, above the unsaturated maximum of 263): they are neither true values nor a lower bound,
  and single bands draw them as brightest. CAI flags: bit 0\~3 = band 1\~4; the document says "0 = saturated", which cannot be checked
  without a sample, so the reader picks the flag value whose pixels have the higher median reflectance.
* Invalid value −9999: at both swath edges about 22 columns of B1, 16 of B2 and 118 of B5 / B10 (narrower 1 km swath); true color is
  transparent where any channel is missing.
* Adjacent frames overlap by 100 lines on each side (frameLineMargin); the overlapping lines have identical times and values, and only one
  copy is kept by observation time: across the Dorian 016 / 017 seam the line interval is 0.064 s everywhere and the latitude step is uniform.
* **True color** (CAI-2; forward = menu 0, backward = menu 11, output names `TrueColor-FWD` / `TrueColor-BWD`).
  **Forward**: R = B3, B = B2, G = synthetic green. The forward view has no green band; the backward B7 (0.546)
  differs by 40° of viewing angle and 65 s, and the parallax of cloud tops between the two views is about 0.8 × cloud height (about 12 km
  for 15 km tops), which would give colored cloud edges. The synthetic green is the one Satima GEO uses for ABI:
  G = 0.91 × 0.976 B^0.668 R^0.347 + 0.09 × B4, computed after Rayleigh correction (on the sunz-only reflectance for the General style).
  Where B2 or B3 saturate (thick cloud, about 63% of a 4° box at Dorian's center) they are replaced by B4 of the same pixel, and where both
  saturate the green is B4 as well (neutral white / gray), so thick cloud shows the B4 gray-level texture.
  The corrected linear reflectance is then multiplied by `[cai] brightness` (default 0.9) before the style is applied: sunlit thick cloud
  at 0.46 km often exceeds 1 (about 40% within ±0.4° of Dorian's eyewall), so without it the General eyewall is clipped to flat white
  (50% clipped) and Worldview is almost all white; with ×0.9 the General clipping drops to 1%, while CIRA changes little.
  - Checked against the backward B7: ForwardBackwardCollocation index_BWD_line / pixel (**1-based**; minus 1 the lat/lon differ by about
    0.15 km) map the backward view onto the forward view; pixels with glint angle > 35° in both views, forward B3 and backward B8 (both
    0.672) within 3%, and no saturation (about 24,000 points in four frames). Median synthetic / B7: cloud 1.02, vegetation 0.97, haze 1.10,
    clear deep ocean 1.21. A refit to B7 (k 0.947, B^0.284 R^0.716) is within ±2% for every class and within 5% when each case is fitted and
    the other tested, but B7 itself is about 5% lower than B2 and B3 over cloud (relative calibration), and the ocean and gray clouds turn
    purple; compared with NASA GIBS true color of Aqua MODIS and S-NPP VIIRS of the same days the AHI coefficients look closest, so they are kept.
  - Over the Bahama banks / glint the measured B7 is 1.4\~1.6 × red, which no synthetic green from blue and red can reproduce (the turquoise
    of MODIS comes out bluish in CAI-2). Using B3 × B7 / B8 where the views agree (B3 ≈ B8) was tried, but in glint the two views differ in
    brightness and only 5% of the pixels qualified, so it was not adopted.
  - CREFL gas absorption borrows the nearby MODIS bands (as for FY-3; 0.378 and 0.864 only ozone); the Rayleigh optical depth decreases
    with height_FWD / _BWD.

  **Backward**: R = B8 (0.672), G = B7 (0.546) × 1.077, B = synthetic blue. The green is measured, so vegetation is greener than in the
  forward view (as in MODIS) and the Campeche and Bahama banks are blue-green. The cloud-top parallax differs between the views, so the
  eye in the two true color images is offset by about 0.8 × cloud height.
  - Green white balance: over cloud B7 is 7% lower than B8 (0.926\~0.929 after Rayleigh correction, the same for Dorian, Milton and every
    brightness bin; forward B2 / B3 is 0.96\~0.99), which makes clouds pink, so B7 is multiplied by 1 / 0.928 (`BWD_GREEN_WB`, true color
    only, not a calibration correction).
  - The synthetic blue is computed after Rayleigh correction: B = 0.949 × B6^0.699 × B8^0.531 × B7^−0.230 (B6 is the 0.378 µm UV band).
    The exponents were fitted to the forward B2 (same collocated points; ocean, haze, vegetation and cloud weighted equally; ±7% when each
    case is fitted and the other tested); k was raised from the fitted 0.914 so the blue / red of cloud equals the forward B2 / B3
    (otherwise clouds turn yellow). Ratio to the forward B2: ocean 1.01, haze 1.05, vegetation 1.14 (slightly cyan), cloud 1.00.
  - Over shallow banks (water absorbs the red, B7 is bright) the red term leaves the blue 1/3 too low and the banks turn green, so between
    B7/B8 1.3→1.7 and B9/B8 1.2→0.9 (water; vegetation has B9/B8 > 2) it blends into 0.944 × B6^0.591 × B7^0.409, which has no red
    term (banks 0.98\~1.01).
  - For the General style the 0.441 µm Rayleigh and ozone are added back to the synthetic blue by inverting CREFL (synthesizing from the
    TOA B6 would be far too blue: the Rayleigh at 0.378 µm is about 1.9 × that at 0.441 µm).
  - Pixels where any visible band (B6, B7, B8; about 55\~64% of a 4° box at Dorian's center) saturates are drawn white, with the
    brightness = max of B9 and the unsaturated B8 and B7 × 1.077. The synthetic blue needs all three bands; replacing only the saturated
    one (as in the forward view) leaves a yellow-green ring around the cloud core (where B8 saturates but B7 does not, B9 is about 4%
    darker than B7 × 1.077).
* Navigation: per-pixel lat/lon in the file (DEM-orthorectified surface position; CAI-2 refers to B4 / B9, absolute accuracy 120 m). The
  sensor zenith of the two views is about 22° (along track), so cloud tops are placed on the side away from the satellite by about
  0.4 × cloud height (about 6 km for 15 km tops): on a descending pass the forward view shifts them SSW and the backward view NNE, and the
  typhoon eye shifts as much.

### Sentinel-3 SLSTR (SLSTR-SAFE)

* Brightness temperatures verified with two night-time Sentinel-3A RBT files of 2016/09/13 (reprocessed, processing baseline 003,
  13:39\~13:45Z, Meranti south of the Bashi Channel); samples in `D:\github\Satima\data`. Night files cannot verify the S1–S6 reflectances.
* **S8 (10.85 µm) has no signal at the cold end**: the S8 counts drop to zero over cold cloud tops and the product leaves them missing
  (`no_signal` in `S8_exception_in`); the original measurement is not in the product (the oblique `S8_BT_io` neither). The limit depends on
  the detector (`detector_in` 0: 201.7 K ≈ −71.4 °C, 1: 204.1 K ≈ −69.1 °C); the two detectors alternate along track, so between the two
  limits every other row is missing. S8 is missing in 10.7% / 5.0% of the two files (74% within 360 km square around Meranti's eye), all of it `no_signal`
  (where S9 < 204 K) plus `unfilled_pixel` at the swath edges (columns 0\~35 and 1480\~1499, outside the scan). S9 (12.0 µm) does not have
  this problem (down to 184 K). `[slstr] s8_cold` chooses how they are drawn:
  - `"s9"` (default): S8 = S9 + d. d is a linear fit of S8 − S9 against S9 (the whole pass; pixels with S9 between the higher limit
    +2\~+18 K, where S8 is never cut off), with half the slope colder than the fitted range, d ≥ 0, and the estimate is no warmer than the
    detector's limit. Both detectors share one line (fitting each on its own range, 2.3 K apart, gives lines that differ by 0.2 K far below
    the limit, i.e. stripes on alternate rows; measured S8 shows no offset between the detectors). For the Meranti pass: d = 0.93 K at
    S9 = −67.1 °C (slope 0.043) and 0.47 K at the coldest S9, −89 °C.
  - Why half the slope: S8 − S9 flattens toward the cold end (slopes of 0.085 / 0.061 / 0.040 for fits over 222\~240 / 214\~230 / 206\~222 K),
    so a straight-line extrapolation is too cold and a constant is too warm, by similar amounts in opposite directions (simulation below:
    line −0.10\~−0.79 K, constant +0.25\~+0.82 K); the middle is taken. The 0.5 was chosen from these two files (`S8_COLD_SLOPE`) and should
    be checked again with samples of other dates or Sentinel-3B.
  - `"floor"`: drawn at the detector's limit (the true value is colder); cold cloud tops are flat, with fine stripes because the two limits differ.
  - `"nan"`: treated as missing (the official product as is).
* Validation of the estimate:
  - Simulated cut-off: raising both detectors' limits by 10 / 18 K and estimating the pixels cut off (whose true value is known) the
    same way gives, for both files and every depth 0\~18 K below the limit, a bias of −0.07\~+0.19 K and an RMSE of 0.33\~0.67 K.
    Using S9 directly as S8 is 0.9\~1.2 K too cold.
  - F2 (the 10.8 µm fire channel with a wider dynamic range) still measures part of the range below the S8 limit: F2 itself is cut at
    200.00 K and is 1.5\~1.7 K warmer than S8 at the cold end (the same at the warm end). After a linear correction from pixels where both
    are valid, over the 43,000 / 12,000 pixels where S8 has no signal but F2 is valid (198\~205 K) the estimate is 0.10 / 0.35 K lower with a
    standard deviation of 0.33 / 0.39 K. F2 covers only a third of the no-signal pixels and needs its own bias correction, so it is not used for filling.
  - The alternate-row difference of the estimate far below the limit (detector 0 is 0.20 K colder than 1) is the same as in S9 itself
    (0.19 K); the measured detector difference of S8 and S9 also grows toward the cold end (0.06 / 0.09 K at −60 °C, < 0.01 K when warm).
  - The extrapolation reaches S9 = 184 K (about 22 K below the fitted range), a few K deeper than the simulation; the split-window
    difference of opaque cold cloud tops tends to 0, consistent with the d ≥ 0 limit.
* S7 (3.74 µm) has separate `invalid_radiance` gaps (radiance ≤ 0) over cold cloud tops (4.9% / 0.8% of the two files); they are not filled.

## True color correction check

| | Solar zenith angle correction | Rayleigh (CREFL) | O3 | H2O | Terrain height | Sharpening | Enhancement |
|---|---|---|---|---|---|---|---|
| VIIRS | already included in SDR | ✔ | climatology | ✔ | ✔ GMTCO Height | I1 ratio sharpening | Simple(sRGB) / WorldView / CIRA |
| MODIS | ✔ (tapering off from 88°) | ✔ | climatology | ✔ | ✔ MOD03 Height | B1 ratio sharpening | CIRA / WorldView |
| METimage | ✔ | ✔ (ISRF-weighted τ) | climatology | ✔ | — sea level | — | CIRA / WorldView |
| OLCI | ✔ | ✔ (including sea-level pressure) | ECMWF | — | ✔ altitude | unsharp mask | CIRA (white-point normalization) / WorldView |
| SGLI | ✔ | ✔ (τR from the JAXA ATBD) | climatology 300 DU (JAXA Koz) | — | — sea level | — (all 250 m) | CIRA / WorldView |
| MVISR | ✔ | ✔ (τR estimated from the band limits) | climatology 0.319 cm-atm | — | — sea level | — | CIRA / WorldView; plus inter-channel gains from thick ice cloud |
| Landsat | ✔ | ✔ (τR at the center wavelength; sensor zenith taken as 0) | climatology 0.319 cm-atm (MODIS CREFL coefficients) | — | — sea level | — | CIRA / WorldView |
| CAI-2 | ✔ | ✔ (τR at the center wavelength) | climatology 0.319 cm-atm (MODIS CREFL coefficients) | ✔ red (MODIS coefficients) | ✔ height_FWD / _BWD | — | CIRA / WorldView; synthetic forward green / backward blue |

SGLI true color uses JAXA's L1B RGB combination R = VN08, G = VN05, B = VN03. VN08 / VN05 saturate over bright cloud (at about 0.49 / 0.67); saturated pixels are filled in from
VN11 (868.5 nm, low gain) to keep clouds from turning cyan; this fill is Satima's own processing, not an official JAXA method.

The CREFL `chand`, `csalbr`, the compositing formula, the solar zenith angle correction and the enhancement curves were originally copied separately in each of four scripts, mathematically exactly the same, and have been gathered into
`satima/po/truecolor.py`. The original scripts and the new version were compared with the same input and the results agree (differences within 1e-6). The coefficients specific to each satellite, the water vapor formulas,
terrain corrections, sharpening methods and enhancement fine-tuning remain in the individual scripts.

## Bugs of the original scripts that were fixed (Satima-PO period)

- VIIRS: the channel name `M10` was read as `M1`; M8–M11 and I3 were treated as brightness temperature, so no data could be read; I4, M12–M14 and M16 had no colormap menu (crash); for single channels, fill rows were removed separately from the data rows and from the latitude / longitude rows, so the two row counts could disagree
- AVHRR-NAT: visible channels raised a NameError; the radiance scaling of CH3A/3B should be 1e4; the scaling of the CH3B central wavenumber should be 1e2 (originally the CH3B brightness temperature was about -212°C and the whole image was blank); 3A/3B were not distinguished by scan line; the number of VEADR records and the dummy MDR were hard-coded; the radiance was printed once for every scan line
- AVHRR-NAT / AVHRR-NC: the band correction formula for brightness temperature was inverted. The official one (AVHRR L1B Product Guide §6.3.4) is T = A + B·T\*, but it was written as (T\* − A)/B, giving brightness temperatures that were too high: about 1.5–2.5 K for CH3B, about 0.1–0.5 K for CH4 and about 0–0.35 K for CH5, the difference growing as cloud tops get colder. Verified by integrating the AVHRR/3 spectral response functions (the A and B fitted from the SRF agree with the coefficients in the file; the error of the official formula is < 0.003 K)
- METimage: channel 11 (2.25 µm reflectance) showed the colormap menu and output 13 identical images; the last channel in the menu was misprinted as 18; the tar branch was missing an import
- SLSTR: visible channels changed from the approximation πL/1500 to πL/(F0·cosθs) (F0 taken from the product per detector, θs interpolated from the tie-point grid, verified by astronomical calculation); the ESA vicarious calibration coefficients are applied only to old-version products (new versions already include them); the processing that drew dark sea surface as white was removed; the channel format in the file names of the two dpi outputs was inconsistent (B8 / B08)
- SGLI: missing values (Error_DN) were treated as the maximum value (about 14% outside the scan range was drawn as bright gray); SW01–SW04 wrongly used the thermal infrared brightness temperature conversion table; the 1 km channels (SW01/02/04) were geolocated incorrectly; latitude / longitude now use spline interpolation in Cartesian coordinates (error about 1/14 of the original, about 10 times faster)
- Center time (the 7 scripts other than MODIS): it used to be estimated linearly from the start and end times of the file according to the middle row of the cropped range; now the actual observation time of the pixel closest to the center point is taken (what MODIS did originally), and the time scales of the formats (TAI / GPS / UTC) are all converted to UTC (`satima/po/obstime.py`). Measured errors of the old method: 24 s when the cropped range is cut off by the file boundary (VIIRS); 50 minutes when the beginning and end of a full-orbit NAT file overlap at high latitudes; 50 s at the edge of the SLSTR conical scan
- Shared: the colormap menu item `10.NHC` should be `10.AVN`; the range check for file selection used the length of the file name `len(h5f)`; the cropped range was one row and one column short; it crashed when there was no data inside the range; `eval(input())` was replaced by the safe `ast.literal_eval`
- MVISR (`SatimaV3-FY1D-NSMC.py`, when it was added in 2026/11): slopes and intercepts of the calibration coefficients were paired wrongly; for visible channels the albedo was treated as a radiance and divided by an assumed solar irradiance;
  brightness temperatures used 1/wavelength as the central wavenumber without band correction; the pixel positions of the tie points were wrong (edges about 24 pixels off); latitude / longitude were read as unsigned integers (scan lines in the southern and western hemispheres were skipped);
  the end-time field of the data header had the wrong type; the number of records to read was taken from the scan line count in the data header (which does not match the actual count); the whole data array was printed every time
- AVHRR-NSMC (`SatimaV3-NOAA-NSMC_accnumpy.py`, when it was added in 2026/11): the band correction of brightness temperature was written as T = A + B·T\* (NOAA KLM uses (T\* − A) / B; NOAA-18 CH4
  is about 0.3 K too warm at 200 K and CH3B about 1.6 K too warm at 300 K); for visible channels the albedo was multiplied by 100π / F and divided by 100, scaling reflectance up by about 2.4 (saturating above 41% albedo);
  the menu offered channel 3 but selecting it crashed; the tie points were spread evenly over pixels 0\~2047 (should be 25\~2025), using interp2d which scipy 1.14 removed; the QC dropped coefficients outside the 2nd / 98th percentiles
  (only for CH1 and CH4, always changing 4% of the scan lines of every file); all scan lines used the date of the first one; it crashed when there was no data in the range.
  The extra division by 1000 / 10 of the visible coefficients, the order of the infrared coefficients and the nonlinearity correction were correct (the NSMC format differs from NOAA KLM)
- GOSAT / GOSAT-2 (`SatimaV3-GOSAT-loop.py`, `SatimaV3-GOSAT-2-loop.py`, when they were added in 2026/12): the GOSAT script reads
  `band3Radiance` whatever band is chosen and divides it by the F0 of the chosen band (band 4 gives band 3 × 952.575 / 252.311, 3.8 times too
  bright); neither applies the Earth–Sun distance d² (±3.4%), and the GOSAT-2 script has no degradation correction (in 2019 B2 about 10% high,
  B4 about 6% low); the −9999 invalid columns are not masked (large negative reflectance); saturated pixels are not handled (B2 / B3 about 25%
  over cloud, with detector stripes); several frames are stacked with `np.vstack`, repeating the 200 overlapping lines; the file index check
  uses the length of a file name `len(h5f)`; the crop drops one row and one column, and with no data in range returns 3 values while the caller
  expects 4 (crash); the center time is that of the middle line of the crop (now the pixel nearest the center); the fallback format of the file
  name time has an extra `d` (`'d%Y%m%d%H%M'`, unused); the HDF5 files are never closed; the GOSAT-2 menu does not tell forward from backward.
  The GOSAT-2 F0, the dataset names and the time formats were correct

## Adding a satellite

Put a `<sensor>-<format>.py` in `sensors/po/`, structured like the other scripts: name the single-file class `<sensor>File` and the reader
`<sensor>Reader` (e.g. `AvhrrFile` / `AvhrrReader`).

```python
from satima.core.colormaps import ask_colormaps
from satima.core.i18n import tr
from satima.po import SatReader, ui

class XxxFile:                    # a single file
    def __init__(self, fullname):
        self.fullname, self.satellite = fullname, 'XXX'
        self.time = ...           # start time (UTC datetime)
        self.end = ...            # end time; leave it unset if the file name has none (or set GRANULE_SECONDS = nominal length in the reader)
    def extract(self, band): ...  # reflectance 0–1 / brightness temperature °C
    def geocoord(self): ...       # lats, lons (same size as the data)
    def row_times(self, nrows):   # observation time of each row (UTC datetime64; for the conversions see satima/po/obstime.py);
        ...                       # if the file has no per-row times, obstime.linear(start, end, nrows) can be used

class XxxReader(SatReader):       # the reader
    NAME = 'XXX-FMT'
    SENSOR = 'XXX'
    DESCRIPTION = '中文說明'
    DESCRIPTION_EN = 'English description'
    PATTERNS = ('XXX_*.h5',)
    SOURCE = 'XXX'                # source column of the data listing

    def make_file(self, name):
        return XxxFile(name)
    def select_band(self):
        self.band = ui.ask_int(tr('輸入頻道：', 'Input the band: '), (1, 2))
    def select_variants(self):    # infrared returns a list of colormaps, the others [None]
        return ask_colormaps(self.cfg, 'ir') if self.band == 2 else [None]
    def prepare(self):            # self.files = the files of this segment (sorted by time); when there are several, concatenate along track (self.concat)
        f = self.files[0]
        data = f.extract(self.band)
        lats, lons = f.geocoord()
        if self.slice_swath(lats, lons) is None:    # sets self.lats / self.lons / self.box
            return False
        self.data = self.crop(data)
        self.time = self.center_time(f.row_times(lats.shape[0]))   # observation time of the pixel closest to the center point
        return True
    def plot(self, canvas, variant):
        if variant is None:
            canvas.mesh(self.lons, self.lats, self.data, cmap='gray', vmin=0., vmax=1.)
            cm = ''
        else:
            cm = canvas.bt_mesh(self.lons, self.lats, self.data, variant)
        return dict(band='B%02d' % self.band, colorbar=cm)

READER = XxxReader
```

* The data listing, continuity rules, data selection, projection and range, colormap menu, coastline, annotation, file name and saving are all handled by the main workflow; nothing extra needs to be written.
* `canvas.mesh()` / `bt_mesh()` / `rgb()` only hand the data to be drawn this time over to the canvas; sampling is done only after the main workflow has decided the image size,
  so `plot()` is called only once for each colormap / style.
* The `band` and `colorbar` returned by `plot()` are filled into the file name and the annotation below the image.
* Formats with one file per band (like VIIRS) must override `segments()` to organize the files into granules and override `begin()` to pick the files for the selected channels; see `sensors/po/VIIRS-HDF5.py` for how it is written.
* Formats that can only read one file at a time set `MULTI_FILE = False`.
* When one reader reads several instruments (like MERSI-HDF5 with MERSI-II / MERSI-LL / …), put the instrument name in `Segment.extra['sensor']` (or override `sensor_label()`); the instrument column of the listing, the annotation and `{sensor}` in file names then use it.
