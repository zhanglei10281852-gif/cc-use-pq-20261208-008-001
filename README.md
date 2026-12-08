# 冷板瞬态热负荷核验器

冷板算例模拟给定功率计划下的温度、热库存、边界换热及测点超温时间。输入采用等厚二维板模型，既可核验不断变化的负载与冷却条件，也能在报告时点保存运行，恢复后继续核算。仓库算例均为合成条件。

## 构建和操作

使用 Linux、Clang 14 或以上与 CMake 3.18 或以上。只有 C++17 标准库及系统的本进程资源查询进入运行程序。若编译器只有版本化的可执行名，CMake 会在常见 Clang 版本中查找。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
./build/coldplate inspect examples/commissioning.plate
./build/coldplate run examples/commissioning.plate --csv build/trace.csv --field build/field.csv
```

`inspect` 列出材料热容、计划热量、栅格化后的功率、初温处各边的净热流及每段步长提示。提示源于中心时间离散显式部分的非负系数界，用来判断是否需要更细的时间步；正常推进仍使用工况指定步长。`run` 默认把时序 CSV 发到标准输出。显式指定 `--csv` 时写入该路径，`--field` 保存停下时的每单元温度、坐标和热容。标准错误上有运行摘要，在 Linux 下包含普通进程／ASan 进程各自实测的峰值 RSS（KiB）。

需要短暂停留时，可用 `--frames` 指定最多生成多少帧后续报告（初始行不计数），再用 `--checkpoint` 保存终态。`verify CASE CHECKPOINT` 验证检查点与当前工况、时钟、温度数组和热账是否一致。用 `run CASE --resume CHECKPOINT` 输出后续报告，不重复输出恢复处的那一行；每份 CSV 都含表头，合并时只保留一个表头。检查点写入同目录的独立暂存路径并在关闭文件后替换。检查点和 CSV 是独立输出文件。一个运行写同一路径时会拒绝已存在的检查点暂存目录，从异常中断遗留的目录中可检查待保存的文件。工况键和检查点校验码用于检测不匹配与意外数据损坏。

刚性段（冷源温度或对流系数突变、载荷切除/投入后的薄层板）可用可选的抗振荡推进：命令行加 `--stabilize`（同义 `--anti-oscillation`），或在工况中写 `stabilize` 指令（见下文“抗振荡推进”）。另有 `--guard-scale F` 与 `--max-substep S` 两个微调参数。

```sh
./build/coldplate run examples/stiff-2x2.plate --csv build/stiff2.csv
./build/coldplate run examples/stiff-layered-192x128.plate --csv build/layer.csv --field build/layer-field.csv
```

如需检查越界和生命周期错误，由独立的构建目录运行 ASan 回归。

```sh
cmake -S . -B build-asan -DCMAKE_BUILD_TYPE=RelWithDebInfo -DTHERMAL_ASAN=ON
cmake --build build-asan
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 ctest --test-dir build-asan --output-on-failure
```

## 工况语法与单位

每行一条指令，`#` 后是注释。坐标从西南角起，尺寸和位置用米，温度单位 °C，时间单位秒。每个矩形给出 `x0 y0 x1 y1`，限定在板内且面积大于零。整数网格两向最少两个单元，总计不超过 1,048,576 单元。所有输入都必须是有限数，且使用 C locale 小数点。

| 指令 | 字段与物理含义 |
| --- | --- |
| `grid` | `nx ny width height thickness`。四侧以板厚乘边长度计面积。 |
| `initial` | 全板起始温度。 |
| `substrate` | 热导率 W/(m·K)，体积热容 J/(m³·K)。 |
| `clock` | 最大 CN 步长、报告间隔、终止时间、PCG 相对残差容差、迭代上限。可在末尾追加 `stabilize [guard_scale] [max_substep_s]` 开启抗振荡细分。 |
| `stabilize` | 全局可选指令，须先于第一段：`stabilize [on\|off] [guard_scale] [max_substep_s]`；裸 `stabilize` 等同 `stabilize on`。别名 `anti_oscillation`、`anti-oscillation`。 |
| `tile` | 物料矩形、热导率、体积热容。按单元中心选材料，重合时后写者覆盖。 |
| `probe` | 名称、矩形、温度上限。探头值是按单元重叠面积加权的温度。 |
| `phase` | 起始时刻。第一段从 0 开始，后续严格递增且小于终止时间。 |
| `load` | 名称、矩形、整个矩形的输入瓦数。和每个单元按相交面积分摊，多个载荷累加。 |
| `side` | 边 `west/east/south/north`，随后是边界种类与参数。 |

工况的四项全局参数、材料区和探头全部先于第一段；可选的 `stabilize` 指令同样只能出现在第一段之前。每段重新列出有效载荷及非绝热边，省略边即绝热，省略载荷即没有该载荷。同一段内边名称和载荷名称各自唯一。边界类型 `insulated` 不加参数，`temperature T` 指定外侧温度，`film T h` 指定流体温度和表面对流系数 W/(m²·K)，`flux q` 指定入热通量 W/m²。负通量表示向外传热。

## 数值口径

二维单元中心有限体积在异材界面使用两段半单元热阻相加；固定边温按半单元导热，流体膜系数还要串接外部热阻。每条共享面在两个单元上用相反符号。推进用 Crank–Nicolson 和 Jacobi 预条件的矩阵自由共轭梯度；达到容差时重新计算真正的线性残差。中心离散对平滑问题提供二阶时间精度，对光滑均匀介质有二阶空间精度。材料用单元中心栅格化，网格若不对齐，材料边界会近似；冷板刚性较强时，较大时间步可能出现瞬态振荡。

步长在下一阶段边沿、报告时点及结束位置截断；跨段步使用旧段系数至边沿，右侧用新段系数。报告行的 `phase` 是该时刻开始生效的段。边界的累计热量正值表示进入板。`stored_delta_j` 是逐步积分的热库存差，`field_balance_j` 是用终态全场和初始场重新计算后扣除实际入热的闭合值。内部面交换不进入外边界累计。超温秒数以每个已接纳步两端的区域平均温度线性插值得出，未越界的首次时刻留空。热点相同时按从西到东、从南到北的单元编号选择最小者。

## 抗振荡推进（可选）

Crank–Nicolson 是二阶 A 稳定格式但不是 L 稳定：当某单元的 `dt·(对角导纳+边界损失)/热容` 超过约 2 时，中心离散右端旧温度系数变号，长步会产生交替符号的瞬态过冲。断电纯扩散段若冷却边恒为 20 ℃、段初全场 40 ℃，未加保护的 2 s 步在 2×2 板上首帧可读到约 8 ℃，低于冷却侧最低温，台架会把它误判成测点失效；短步与长步因此报出不同量级的低温。

开启抗振荡设置后（工况 `stabilize on`、`clock` 行尾追加 `stabilize`，或命令行 `--stabilize`），运行器对每个段按

```
λ_max = max_i (mesh.diagonal[i] + phase.loss[i]) / mass[i]
cap   = guard_scale · 2 / λ_max        # guard_scale 默认 1.0
```

计算该段的包络安全子步上限（与 `inspect` 的 `suggested_step` 同源），并把每个已按报告时点、阶段边沿和终止位置截断的名义区间，等分为若干个长度不超过 `cap`（若给了 `max_substep` 再与之取小）的**实际接纳 CN 子区间**。阶段切换后按新段系数重新计算上限，因此冷源或载荷变更后的刚性段同样被覆盖。默认关闭时推进路径与历史完全一致，已有 CSV、检查点和测试口径不变。

子区间只是内部推进：报告时点、报告帧数、每行 `phase` 归属、每条边累计热量的梯形积分口径全部不变；每个子区间都经过同一个 `Integrator::step` 与 `Monitor::accept`，所以边界累计热量、热账和探头超温时长都来自实际接纳的子区间，跨超温点的时长按子区间两端线性插值累计。程序不裁剪任何温度，也不把内部子点增发成报告帧。

在无段内载荷、无外加热通量且冷却边温恒定的验收工况，`dt ≤ 2/λ_max` 保证 CN 更新的旧场系数非负、隐式矩阵为 M 矩阵，离散最大值原理使每个接纳子步的全场都落在“段初温度与边温”的包络内（浮点与求解残差余量另计，验收允许 1e-7 ℃）。开启该设置时， guarded 路径还把 PCG 相对残差容差的下限取为 1e-13（工况给出更严容差时保留更严值），使数百个子步后的累计热账仍稳定在 1e-5 J 以内。对本就满足守卫的平滑问题，细分不触发，路径仍是普通 CN；仓库平滑余弦参考在步长减半时误差比约为 4.0（要求至少 3.7）。

刚性验收工件为 `examples/stiff-2x2.plate`（外边 20 ℃、初值 40 ℃、无源 2×2，名义步 2 s）与 `examples/stiff-layered-192x128.plate`（混合一至两单元厚薄层的 192×128 板，同样 20 ℃ 外边、40 ℃ 初值、无源）。`tests/anti_oscillation.cpp` 在同一次运行中检查报告端与每个接纳子步的温度包络（1e-7 ℃）、不超过 1e-5 J 的热账闭合、探头跨限时长（并与 0.002 s 固定细步 CN 参考互校）、稳定化检查点的逐帧续跑一致性，以及平滑参考减半误差比 ≥ 3.7；`tests/stiff_cli.cmake` 经 CLI 复核两个算例的行数、包络列和 192×128 普通构建峰值 RSS ≤ 64 MiB（实测约 7 MiB）。

CTest 校验独立的二维绝热余弦解析模态、时间指数精确衰减、两层板串联热阻和均匀体源的线性温升。台架回归覆盖阶段切换、非共格边沿、相反符号边热流及部分运行后的精确续跑；`anti_oscillation` 与 `stiff_cli` 覆盖抗振荡设置的语法、包络、热账、测点时长、检查点和内存预算。普通构建对 `examples/commissioning.plate` 与 `examples/stiff-layered-192x128.plate` 的 192×128 网格执行 64 MiB 峰值 RSS 预算。ASan 构建（`-DTHERMAL_ASAN=ON`）下全部六个测试套件（含抗振荡与 CLI 边界回归）均须通过。
