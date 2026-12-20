# CGFD2D-elastic Python 工具集


## 依赖

- Python >= 3.10
- numpy, netCDF4, matplotlib, scipy（保存 `.mat`）, Pillow（快照 GIF）

## 目录结构

| 目录 | 说明 |
|---|---|
| `common/` | JSON 配置读取（忽略 `#` 注释键）、NetCDF 采集（`gather_coord/media/metric/snap`） |
| `post/` | 后处理绘图：`draw_grid_coord.py`, `draw_media.py`, `draw_metric.py`, `draw_snap.py`, `draw_seismo_line.py`, `draw_seismo_recv.py` |
| `saclab/` | SAC 工具：`rsac/wsac/bsac/ch/lh/p1/p2/rqhd/rqbn/marktimes` |
| `prep_medium/` | 2D 介质文件（C 程序可直接读取）：`media_io.py` 及 `gen_*_lay.py` / `gen_eliso_grid.py` |
| `tests/` | 单元测试（unittest） |

## 使用

所有脚本在文件顶部设置路径/绘图参数后直接运行，例如：

```bash
cd python/prep_medium
MPLBACKEND=Agg python3 gen_eliso_lay.py   # 生成 basin_el_iso.md2lay
cd ../post
python3 draw_media.py                     # 读取脚本顶部 output_dir 中的 NetCDF 绘图
```

生成 `.md2lay` 后，可在仿真 JSON 配置中设置：

```json
"medium": {
  "type": "elastic_iso",
  "input_way": "infile_layer",
  "infile_layer": "basin_el_iso.md2lay",
  "equivalent_medium_method": "loc"
}
```

网格介质同理，使用 `"input_way": "infile_grid"` 和 `.md2grd` 文件。

## 网格生成

本仓库不再包含网格生成脚本（原 `example/prep_grid` 已删除）。计算网格需要使用同组织 GitHub 仓库中的 [2d_grid_generate_python](https://github.com/hpc-lee/2d_grid_generate_python) 项目生成：

- 支持 elliptic / hyperbolic / parabolic 曲线网格生成及后处理；
- 将生成的 `coord_px0_pz0.nc` 放入网格目录后，在仿真 JSON 配置中设置：

```json
"grid_generation_method" : {
  "import" : "/path/to/grid_dir"
}
```

- 或者使用程序内置的笛卡尔网格：

```json
"grid_generation_method" : {
  "cartesian" : {
    "origin"  : [0.0, -3990.0],
    "inteval" : [10.0, 10.0]
  }
}
```

## 数据格式说明

- **NetCDF 输出**（由 C 程序写出）：
  - `coord_px0_pz0.nc`: `x`, `z`，维度 `(k, i)`，属性 `count_of_physical_points = [ni, nk]`
  - `metric_px0_pz0.nc`: `jac`, `xi_x`, `xi_z`, `zeta_x`, `zeta_z`
  - `media_px0_pz0.nc`: `rho` 及按介质类型的 `kappa` / `lambda,mu` / `c11,c13,c33,c55` / `c11,c13,c15,c33,c35,c55`
  - `<snapshot.name>.nc`: 维度 `(time, k, i)`，变量 `time` 及 `Vx,Vz,...`
  - 绘图函数返回/使用的二维数组形状均为 `(nk, ni)`（按 z 行、x 列存储）
- **SAC**：小端二进制（70 float32 + 40 int32 + 192 字节字符头 + float32 数据）。
- **介质文件**（对照 `src/media/media_read_file.cpp`）：
  - 层状格式 `.md2lay`：`media_type`、界面数 `NI`，每个界面 `npoint` + 每点
    `xloc elev prop prop_coef prop_pow ...`，物性沿深度按
    `value = base + coef * (elev_if - z)**pow` 变化；界面按从浅到深排列。
  - 网格格式 `.md2grd`：`media_type`、层数 `NL`、每层垂向网格点数 `NGz[]`、
    `NX MINX DX`，随后逐层逐个网格面 × x 输出 `elev prop ...`。
  - 2D 读取器对 `elastic_vti_thomsen` 不读取 `gamma`，对
    `elastic_tti_thomsen` 不读取 `gamma`/`azimuth`，对 `elastic_aniso_cij`
    仅读取 `rho,c11,c13,c15,c33,c35,c55`，Python 生成脚本按此输出。

## 迁移说明

- `example/prep_medium` 中的示例模型保留为 2D 版本：原 3D 模型沿 x-z 平面取切片，盆地模型取穿过盆地中心的 y 切片，`gen_eliso_grid` 取 y=0 切片；输出文件扩展名为 `.md2lay` / `.md2grd`。
- `gen_1cmp_lay.py` 输出 `can4_rho.md2lay`、`can4_vp.md2lay`、`can4_vs.md2lay`（`media_type = one_component`）。
- `saclab/marktimes.py` 依赖外部 TTBox 数据/函数，仓库中不存在，调用时会给出明确错误提示。

## 测试

```bash
cd python
MPLBACKEND=Agg python3 -m unittest discover -s tests -v
```
