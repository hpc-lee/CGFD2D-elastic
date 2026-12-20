# CGFD2D-elastic Python Tools

The MATLAB scripts previously in `mfiles/`, `example/prep_grid/`, and
`example/prep_medium/` have been migrated to Python (2D version).  The layout
follows the `2d_grid_generate_python` project: shared modules plus one
directory per task, with parameters defined at the top of each script so the
script can be run directly.

## Dependencies

- Python >= 3.10
- numpy, netCDF4, matplotlib, scipy (for saving `.mat` files), Pillow (for
  snapshot GIFs)

## Directory Structure

| Directory | Description |
|---|---|
| `common/` | JSON config reader (ignores keys starting with `#`), NetCDF gather routines (`gather_coord/media/metric/snap`) |
| `post/` | Post-processing and plotting: `draw_grid_coord.py`, `draw_media.py`, `draw_metric.py`, `draw_snap.py`, `draw_seismo_line.py`, `draw_seismo_recv.py` |
| `saclab/` | SAC utilities: `rsac/wsac/bsac/ch/lh/p1/p2/rqhd/rqbn/marktimes` |
| `prep_medium/` | 2D media files readable by the C solver: `media_io.py` and `gen_*_lay.py` / `gen_eliso_grid.py` |
| `tests/` | Unit tests (unittest) |

## Usage

Set paths and plotting parameters at the top of each script and run it
directly, for example:

```bash
cd python/prep_medium
MPLBACKEND=Agg python3 gen_eliso_lay.py   # generate basin_el_iso.md2lay
cd ../post
python3 draw_media.py                     # plot NetCDF data from output_dir
```

After generating a `.md2lay` file, configure the simulation JSON as follows:

```json
"medium": {
  "type": "elastic_iso",
  "input_way": "infile_layer",
  "infile_layer": "basin_el_iso.md2lay",
  "equivalent_medium_method": "loc"
}
```

Grid media files use `"input_way": "infile_grid"` with `.md2grd` files.

## Grid Generation

Grid generation scripts are no longer included in this repository (the
original `example/prep_grid` directory has been removed).  Computational
grids must be generated with the separate
[2d_grid_generate_python](https://github.com/hpc-lee/2d_grid_generate_python)
project in the same GitHub organization:

- It supports elliptic, hyperbolic, and parabolic curvilinear grid generation
  and post-processing;
- Place the generated `coord_px0_pz0.nc` in a grid directory and configure the
  simulation JSON as:

```json
"grid_generation_method" : {
  "import" : "/path/to/grid_dir"
}
```

- Alternatively, use the built-in Cartesian grid:

```json
"grid_generation_method" : {
  "cartesian" : {
    "origin"  : [0.0, -3990.0],
    "inteval" : [10.0, 10.0]
  }
}
```

## Data Formats

- **NetCDF outputs** (written by the C solver):
  - `coord_px0_pz0.nc`: `x`, `z`, dimensions `(k, i)`, attribute
    `count_of_physical_points = [ni, nk]`
  - `metric_px0_pz0.nc`: `jac`, `xi_x`, `xi_z`, `zeta_x`, `zeta_z`
  - `media_px0_pz0.nc`: `rho` plus, depending on media type, `kappa` /
    `lambda,mu` / `c11,c13,c33,c55` / `c11,c13,c15,c33,c35,c55`
  - `<snapshot.name>.nc`: dimensions `(time, k, i)`, variable `time` plus
    `Vx,Vz,...`
  - All 2D arrays returned by the gather/plotting routines have shape
    `(nk, ni)` (z rows, x columns)
- **SAC**: little-endian binary (70 float32 + 40 int32 + 192-byte character
  header + float32 data).
- **Media files** (matching `src/media/media_read_file.cpp`):
  - Layer format `.md2lay`: `media_type`, number of interfaces `NI`, then for
    each interface `npoint` and per point
    `xloc elev prop prop_coef prop_pow ...`; properties vary with depth as
    `value = base + coef * (elev_if - z)**pow`, with interfaces ordered from
    shallow to deep.
  - Grid format `.md2grd`: `media_type`, number of layers `NL`, vertical grid
    point count per layer `NGz[]`, `NX MINX DX`, followed by `elev prop ...`
    for each grid surface and x position.
  - The 2D reader does not read `gamma` for `elastic_vti_thomsen`, does not
    read `gamma`/`azimuth` for `elastic_tti_thomsen`, and reads only
    `rho,c11,c13,c15,c33,c35,c55` for `elastic_aniso_cij`; the Python
    generators follow these formats.

## Migration Notes

- The example models from `example/prep_medium` are retained as 2D versions:
  the original 3D models are sliced on the x-z plane (basin models use the y
  slice through the basin center, `gen_eliso_grid` uses y=0).  Output file
  extensions are `.md2lay` / `.md2grd`.
- `gen_1cmp_lay.py` writes `can4_rho.md2lay`, `can4_vp.md2lay`, and
  `can4_vs.md2lay` (`media_type = one_component`).
- `saclab/marktimes.py` depends on external TTBox data/functions that are not
  included in this repository and reports a clear error when called.

## Tests

```bash
cd python
MPLBACKEND=Agg python3 -m unittest discover -s tests -v
```
