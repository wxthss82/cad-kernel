# cad

一个 C++17 实体建模引擎,无第三方依赖。同一个形状有三种表示,各管各的事,另有一套自由曲线曲面:

- **多边形边界表示**(`Solid`):精确的平面几何。基本体、拉伸/旋转、BSP 布尔运算、平面切割、质量属性。
- **有符号距离场**(`sdf::Field`):形状是一个函数,内部为负、表面为零。并集就是取 `min`,不会失败;圆角过渡、偏移、抽壳各一行。代价是取网格要采样。

- **带拓扑的 B-Rep**(`brep::Body`):面落在解析曲面上(平面、圆柱、圆锥、球、环面),由相邻面共享的边围成。圆柱就是圆柱,体积算出来是 πr²h,不含离散误差;实体之间可以做精确的布尔运算(并、差、交),棱边可以倒角和圆角,还可以整体偏移、抽壳和拔模,也可以由截面放样、沿路径扫掠出来,结果仍然是解析曲面;可以读写 STEP,与其他 CAD 系统交换。

- **NURBS 曲线和曲面**(`nurbs::Curve`、`nurbs::Surface`):由控制点、权和节点向量给出的自由形状。可以过点插值、最小二乘拟合、回转、拉伸、直纹、蒙皮放样;带权时圆、椭圆、球、环面都是精确的;可以求曲线与曲线、曲面、平面的交点,可以读写 STEP;B-Rep 的边和曲面可以精确转成 NURBS。

它们在网格处相接:NURBS 曲面经 `tessellate` 得到三角网格(闭合曲面得到水密网格),距离场经网格器得到三角网格,B-Rep 经 `tessellate` 得到多边形实体,`toSolid` 把网格交给多边形内核继续切割、布尔和导出。

在这之上是一门参数化的模型语言(`.cad` 文件)、命令行工具 `cad` 和一个直接出 PNG 的渲染器。

## 构建

需要 CMake ≥ 3.16 和支持 C++17 的编译器。

```sh
cmake -S . -B build -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure   # 或直接运行 ./build/cad_tests
./build/cad_tests mesher script              # 只跑名字里含这些词的测试
./build/cad_demo out                          # 生成示例零件到 out/
./build/cad_gui                               # 图形界面:原生窗口(需要 SDL2)
./build/cad_web --open                        # 图形界面:浏览器里的网页(无依赖)
```

示例程序会写出 7 个零件(经典 CSG 件、法兰及其剖切件、支架、带轮及其 270° 剖视、扭转柱),可用任意 STL/OBJ 查看器打开;另有 `parts.step`(带轮和带孔板的精确 B-Rep)、`flange.step`(用 B-Rep 布尔运算做出的法兰:圆盘并轮毂、减中心孔、减 6 个螺栓孔)和 `blended.step`(同一个法兰加上轮毂根部圆角和三处倒角,外加一个所有棱和角都倒圆的方块)、`moulded.step`(一个注塑托盘:方块倒圆竖棱、四周拔模 4°、从顶面抽壳到壁厚 2)和 `swept.step`(一段在两个平面里拐弯的空心管、一根 S 形方截面导轨、一个放样后抽壳的料斗);还有两个 NURBS 曲面的网格:`bottle.stl`(过几个点的样条轮廓回转成的瓶子,闭合)和 `roof.obj`(过三道不同形状的拱蒙皮出来的马鞍形屋面),它们的精确几何另存在 `freeform.step` 里;`freeform_solids.step` 是以 NURBS 曲面为面的三个实体(瓶子、带山墙和地面的屋面厅、自由轮廓拉伸的旋钮),`hall.stl` 是其中屋面厅的网格。

## 模型文件与命令行

模型文件是一串 S 表达式:定义和形状。数值定义就是模型的参数,可以在命令行上改。

```lisp
; examples/models/bracket.cad(节选)
(define leg    50)
(define fillet 10)
(define hole    4)
...
(difference
  (intersection (smooth-union fillet base wall) envelope)
  (translate (* leg 0.68) 0 0 drill)
  (translate 0 0 (* leg 0.68) (rotate 0 1 0 90 drill)))
```

```sh
./build/cad examples/models/bracket.cad                       # 参数和包围盒
./build/cad examples/models/bracket.cad --mass                # 体积、质心、惯量、拓扑
./build/cad examples/models/bracket.cad -o bracket.stl --res 128
./build/cad examples/models/cup.cad --render cup.png --view 60 30
./build/cad examples/models/bracket.cad -D fillet=22 -D hole=2 --render big_fillet.png
```

`--mass` 会报告网格是不是实体、有几个连通块、亏格是多少(支架两个孔,亏格 2;杯子一个把手,亏格 1)。出错时指出行号,例如 `line 3: unknown operator: boxx`。

| 类别 | 算子 |
| --- | --- |
| 数值 | 字面量、名字、`+ - * / min max abs sqrt sin cos tan`、`pi`;角度用度 |
| 基本体 | `(sphere r)` `(box x y z)` `(rounded-box x y z r)` `(cylinder r h)` `(cone r1 r2 h)` `(capsule x1 y1 z1 x2 y2 z2 r)` `(torus R r)` `(half-space nx ny nz w)` |
| 轮廓 | `(polygon x1 y1 x2 y2 ...)` → `(extrude h 轮廓)` `(revolve 轮廓)` |
| 布尔 | `(union ...)` `(intersection ...)` `(difference ...)` |
| 过渡 | `(smooth-union k ...)` `(smooth-intersection k ...)` `(smooth-difference k ...)` |
| 修改 | `(offset d a)` `(shell t a)` `(translate x y z a)` `(rotate ax ay az 度 a)` `(scale s a)` `(mirror nx ny nz a)` |
| 阵列 | `(linear-pattern n dx dy dz a)` `(circular-pattern n ax ay az a)` |

顶层的多个形状取并集。示例在 `examples/models/`:`bracket.cad`、`knob.cad`、`cup.cad`。

命令行也直接读 STEP 文件(`.step` / `.stp`),这时处理的是精确几何,不经过距离场:

```sh
./build/cad out/parts.step                    # 每个实体的面/边/顶点数、亏格、曲面类型,并校验拓扑
./build/cad out/parts.step --mass             # 在解析曲面上积分得到的体积、面积、质心、惯量
./build/cad out/parts.step -o parts.stl --segments 96   # 离散成网格(每整圈 96 段)
./build/cad out/parts.step -o copy.step       # 读入后重新写出
./build/cad plate.step --union boss.step --subtract drill.step -o part.step --mass
                                              # 零件之间的精确布尔运算,按给出的顺序执行
./build/cad part.step --fillet 2 -o soft.step # 所有尖棱倒圆角 R2(--chamfer 2 则是倒角)
./build/cad part.step --edge-list             # 列出每条边的编号、类型和位置
./build/cad part.step --chamfer 1 --edges 0,5 --fillet 3 --edges 12 -o out.step
                                              # 只处理指定编号的边;多个倒角/圆角按顺序执行
./build/cad part.step --face-list             # 列出每个面的编号、类型、名字和朝向
./build/cad part.step --shell 2 --faces 5 -o tray.step     # 抽壳到壁厚 2,5 号面敞开
./build/cad part.step --draft 4 -o drafted.step            # 沿 +Z 脱模的所有侧壁拔模 4°
./build/cad part.step --draft 4 --pull 0,0,-1 --neutral 0,0,0 --faces 0,1 -o d.step
                                              # 指定脱模方向、中性面上的一点和要拔模的面
```

`.cad` 模型是距离场,没有面和边,所以不能写成 STEP。

## 距离场的 C++ 接口

```cpp
#include "cad/cad.hpp"
using namespace cad;

sdf::Field body = sdf::smoothUnite(sdf::roundedBox({60, 40, 10}, 2),
                                   sdf::cylinder(12, 20).translated({0, 0, 5}), 4);
sdf::Field part = body - sdf::cylinder(6, 50).translated({0, 0, -10});

sdf::MeshOptions options;
options.resolution = 128;
TriMesh mesh = sdf::mesh(part, options);     // 行进四面体;闭合、流形、绕向一致
MeshReport report = inspect(mesh);           // isSolid()、components、genus
writeStlBinary(mesh, "part.stl");
writePng(render(part), "part.png");          // 球面追踪

Solid half = toSolid(mesh).cut({1, 0, 0}, 0);   // 交给多边形内核剖开
```

## 多边形内核

```cpp
#include "cad/cad.hpp"
using namespace cad;

// 带孔的板:长方体减去圆柱
Solid plate = makeBox({40, 40, 5}, {0, 0, 2.5});
Solid hole  = makeCylinder(6, 10, 48).translated({0, 0, -2});
Solid part  = plate - hole;

MassProperties mp = part.massProperties();   // 体积、表面积、质心
writeStlBinary(part.triangulate(), "part.stl");
```

| 功能 | 接口 |
| --- | --- |
| 基本体 | `makeBox` `makeSphere` `makeCylinder` `makeCone` `makeTorus` |
| 拉伸 | `extrude(轮廓, 高度, ExtrudeOptions)`:凹轮廓、带孔轮廓(`holes`)、扭转(`twist`)、锥度(`scale`) |
| 旋转 | `revolve(轮廓, 分段数, 角度)`:整周或任意角度,非整周时自动封口 |
| 布尔运算 | `a \| b` 并集、`a - b` 差集、`a & b` 交集(或 `unite` / `subtract` / `intersect`) |
| 变换 | `translated` `rotated` `scaled` `mirrored`(镜像) `transformed(Mat4)` |
| 阵列 | `linearPattern`(线性) `circularPattern`(环形) |
| 切割 | `cut(法向, w)`:保留平面背面一侧并封口;逐面裁剪,对几十万面的网格也快 |
| 查询 | `bounds` `massProperties`(体积、表面积、质心、惯性张量) `triangulate` `inspect`(网格拓扑) |
| 导入导出 | `readStl`(二进制/文本自动识别) `writeStlBinary` `writeStlAscii` `writeObj` |

```cpp
// 扭转 120°、顶部收缩到 60%、带方孔的六棱柱
ExtrudeOptions opt;
opt.twist = radians(120);
opt.scale = 0.6;
opt.holes = {{{-6, -6}, {6, -6}, {6, 6}, {-6, 6}}};
Solid column = extrude(hexagon, 80, opt);

Solid holes  = circularPattern(hole, {0, 0, 1}, 6);      // 6 个孔均布一周
Solid half   = readStl("flange.stl").cut({1, 0, 0}, 0);  // 读入后沿 x = 0 剖开
Inertia i    = half.massProperties().inertia;            // 过质心的转动惯量(单位密度)
```

约定:右手坐标系,Z 轴向上;角度用弧度(`radians(度)` 可换算);`Solid` 是不可变值,每个操作返回新实体。参数非法时工厂函数抛 `std::invalid_argument`,写文件失败抛 `std::runtime_error`。

## B-Rep 与 STEP

```cpp
#include "cad/cad.hpp"
using namespace cad;

// 阶梯轴:(半径, z) 轮廓绕 Z 轴旋转。水平段成平面,竖直段成圆柱,斜段成圆锥
brep::Body shaft = brep::revolve({{0, 0}, {10, 0}, {10, 30}, {6, 34}, {6, 60}, {0, 60}});

brep::Report r = shaft.validate();           // 拓扑校验;r.genus 是亏格
MassProperties mp = shaft.massProperties();  // 精确到舍入误差,不经过离散
brep::writeStep(shaft.rotated({1, 0, 0}, radians(90)), "shaft.step");

for (const brep::Body& body : brep::readStep("shaft.step")) {
    Solid mesh = body.tessellate(64);        // 每整圈 64 段,交给多边形内核
    writeStlBinary(mesh.triangulate(), "shaft.stl");
}

// 布尔运算:板上立一个凸台,再钻一个通孔。结果仍是平面和圆柱面
brep::Body plate = brep::makeBox({40, 40, 10});
brep::Body boss  = brep::makeCylinder(12, 20).translated({0, 0, 5});
brep::Body drill = brep::makeCylinder(8, 60).translated({0, 0, -30});
brep::Body part  = (plate | boss) - drill;   // 或 unite / subtract / intersect
part.validate().genus;                       // 1:一个通孔
part.massProperties().volume;                // 精确值
brep::writeStep(part, "part.step");

// 倒角和圆角:按边的编号选边。sharpEdges 给出所有尖棱,edgesOfFace 给出某个面周围的棱
brep::Body block = brep::makeBox({50, 30, 20});
brep::Body soft  = brep::fillet(block, brep::sharpEdges(block), 3);       // 12 条棱 + 8 个球面角
brep::Body bevel = brep::chamfer(block, brep::edgesOfFace(block, "z+"), 2);  // 顶面一圈倒角

// 拔模和抽壳:按面的编号选面。侧壁沿 +Z 脱模倾斜 4°(底面不动),再从顶面掏空到壁厚 2
Vec3 up{0, 0, 1};
brep::Body drafted = brep::draft(block, brep::facesAlong(block, up), up, {0, 0, -10}, radians(4));
brep::Body tray    = brep::shell(drafted, brep::facesFacing(drafted, up), 2);

// 扫掠:路径由直线段和圆弧首尾相切地接起来。圆截面扫出实心杆,从两端抽壳就是管子
brep::Path run = brep::Path({0, 0, 0}, up)                 // 起点和出发方向
                     .line(30)
                     .arc(15, radians(90), {1, 0, 0})      // 弯曲半径 15,转 90°,朝 +X 弯
                     .line(25);
brep::Body rod = brep::sweepCircle(5, run);
std::vector<int> ends = brep::facesNamed(rod, "start");
ends.push_back(brep::facesNamed(rod, "end")[0]);
brep::Body pipe = brep::shell(rod, ends, 1);
// 多边形截面:第三个参数指定截面 x 轴的朝向
brep::Body rail = brep::sweep({{-3, -3}, {3, -3}, {3, 3}, {-3, 3}},
                              brep::Path({0, 0, 0}, up, {1, 0, 0}).line(20).arc(12, radians(60), {1, 0, 0}));

// 放样:依次穿过各个截面。多边形按顶点一一对应连成平面,同轴的圆连成圆锥
using brep::Section;
brep::Body hopper = brep::loft({Section::polygon({{-5, -5}, {5, -5}, {5, 5}, {-5, 5}}, 0),
                                Section::polygon({{-20, -12}, {20, -12}, {20, 12}, {-20, 12}}, 25)});
brep::Body vase   = brep::loft({Section::circle({0, 0, 0}, up, 2), Section::circle({0, 0, 3}, up, 1),
                                Section::circle({0, 0, 5}, up, 3)});
brep::Body spire  = brep::loft({Section::polygon({{-2, -2}, {2, -2}, {2, 2}, {-2, 2}}, 0),
                                Section::point({0, 0, 6})});                   // 收到一个尖点
```

| 功能 | 接口 |
| --- | --- |
| 建模 | `brep::makeBox` `makeCylinder` `makeCone` `makeSphere` `makeTorus` `extrude(轮廓, 高度, 孔)` `revolve(轮廓)` |
| 数据 | `Body` 持有 `vertices`、`edges`(直线或圆弧)、`faces`(曲面 + 朝向 + 环 + 名字),都是公开的普通结构 |
| 校验 | `validate()`:每条边正反各用一次、环闭合、顶点在曲线和曲面上、每个顶点周围的面连成一圈、欧拉–庞加莱公式 V − E + 2F − L = 2(壳数 − 亏格)、体积为正;`shells()` 把互不相连的壳拆成单独的 `Body` |
| 质量属性 | `massProperties()`:曲面片上做高斯求积,平面用格林公式化成边界积分;体积、面积、质心、惯性张量 |
| 布尔运算 | `a \| b` 并集、`a - b` 差集、`a & b` 交集(或 `brep::unite` / `subtract` / `intersect`);结果为空时返回没有面的 `Body`,做不了的情形抛 `std::runtime_error` |
| 倒角、圆角 | `brep::chamfer(实体, 边编号, 距离)`、`brep::fillet(实体, 边编号, 半径)`;凸棱去料、凹棱补料;新面名为 `"chamfer"` / `"fillet"`。选边:`sharpEdges(实体)`、`edgesOfFace(实体, 面名)`,或自己按 `edges` 里的几何筛选 |
| 多面体 | `brep::makePolyhedron(点, 面)`:每个面按从外面看逆时针的顺序列出顶点编号,必须是平面且围成合法实体 |
| 放样 | `brep::loft(截面列表)`,截面是 `Section::polygon`(平面多边形)、`Section::circle` 或 `Section::point`(只能在两端)。多边形之间顶点一一对应,四点共面的侧面是一个平面,扭转的侧面沿较短的对角线折成两个三角形;圆必须同轴且互相平行,侧面是圆锥或圆柱。两端的面名为 `"start"` / `"end"`,其余为 `"side"` |
| 扫掠 | `brep::sweep(多边形截面, 路径)`、`brep::sweepCircle(半径, 路径)`。`Path(起点, 方向[, 截面 x 轴])` 之后用 `.line(长度)` 和 `.arc(弯曲半径, 角度, 朝哪边弯)` 接出一条没有折角的路径;截面始终垂直于路径,只随弯头转动。路径闭合时得到没有端面的环。面名同放样 |
| 偏移 | `brep::offset(实体, 距离)`:每个面沿外法向移动(负值向内),尖角保持尖角;`offsetFaces(实体, 每面的距离)` |
| 抽壳 | `brep::shell(实体, 敞开的面, 壁厚)`:原实体减去向内偏移的副本;不给敞开面则留下封闭空腔。内壁的面名为 `"inside"` |
| 拔模 | `brep::draft(实体, 面, 脱模方向, 中性面上的点, 角度)`:面的外法向朝脱模方向转过给定角度(外壁沿脱模方向收小,孔变大),与中性面的交线不动;平面绕中性线倾斜,轴线沿脱模方向的圆柱变成圆锥 |
| 选面 | `facesNamed(实体, 名字)`、`facesFacing(实体, 方向)`(朝向该方向的平面)、`facesAlong(实体, 方向)`(沿该方向的侧壁:平行于它的平面、绕它的圆柱和圆锥) |
| 变换 | `translated` `rotated` `transformed(Mat4)`,只接受刚体运动 |
| 离散 | `tessellate(每圈段数)` → `Solid`;边在两侧的面上取同样的采样点,所以网格水密 |
| STEP | `writeStep` / `stepText` 写 AP214(`MANIFOLD_SOLID_BREP` + `ADVANCED_FACE`,毫米);`readStep` / `parseStep` 读回 `Body` |

拓扑按 STEP 的习惯组织,所以写出去是直接对应的:整圆是一条首尾同顶点的边,圆柱侧面沿一条接缝线闭合,球面只有一个面、一条从南极到北极的接缝,环面只有一个顶点、两条圆边。

布尔运算的做法:每个面被另一个实体的曲面切开(曲面两两求交,交线只能是直线或圆),切出的每一片取一个内部点,用射线法判断它在另一个实体的内部、外部还是贴在表面上,按运算类型决定去留,最后把留下的面沿公共边缝合并校验。贴合的面(两个零件面贴面、孔底与板面齐平)按法向同向或反向分别处理。

能做的组合:
- 平面与平面,任意位置(盒子、拉伸体之间的各种切割、开槽、拼接)。
- 同轴的回转面之间,以及垂直于轴线的平面:钻孔、沉孔、锥孔、凸台、阶梯轴、同轴的球与环面。
- 轴线平行的圆柱之间,平行于轴线的平面切圆柱(铣扁、键槽、破边的孔)。
- 过轴线的平面切圆锥和环面。
- 任意平面切球,球与球,轴线过球心的圆柱钻球;同一个球面上的各个切口必须共用一根轴线(垂直于它或通过它)。

倒角和圆角也是用布尔运算做的:沿每条选中的棱造一个小实体(倒角是三角形截面,圆角是棱与滚动圆之间的那一块),凸棱处减掉,凹棱处并上。直棱得到平面或圆柱面,整圆棱得到圆锥面或环面,三条圆角在直角顶点汇合处补一块八分之一球面。

能倒的棱:
- 两个平面之间的直棱,夹角任意,凸凹均可。
- 整圆棱,两侧是与它同轴的平面、圆柱或圆锥:孔口、凸台根部、轴肩、圆柱和圆台的端面边。
- 倒角可以任意多条在同一顶点相交;圆角只能三条在直角凸顶点相交(例如方块的角)。

偏移、抽壳和拔模共用一套做法:拓扑不变,只换每个面下面的曲面(平面平移或倾斜,圆柱、球改半径,圆柱变圆锥……),然后把每个顶点重新解成它周围各曲面的交点,每条边重新定成过这些点的直线或圆,最后逐条检查边确实落在两侧的新曲面上。圆角面与相邻面的相切关系在偏移和整体拔模后保持不变,所以带圆角的零件也能抽壳和拔模。

扫掠也建在布尔运算上:直线段上截面扫出棱柱(圆截面是圆柱),圆弧段上是回转体(圆截面是环面)被一个楔形块切出的一段,各段再用并集接起来。因为相邻两段在接头处相切,接头两侧的面是同一个曲面或相切的曲面,合并后只留下必要的棱。截面经过路径中心时,体积等于截面面积乘以路径长度,测试就是这样核对的。放样不经过布尔运算:多边形截面直接拼成多面体,同轴的圆拼成一条折线轮廓再回转。

## NURBS 曲线与曲面

```cpp
#include "cad/cad.hpp"
using namespace cad;

// 曲线:过点插值、最小二乘拟合、精确的圆和椭圆弧,或直接给控制点、节点和权
nurbs::Curve spline = nurbs::interpolate({{0, 0, 0}, {1, 2, 0}, {3, 3, 1}, {5, 1, 2}}, 3);
nurbs::Curve ring   = nurbs::circle({0, 0, 0}, {0, 0, 1}, 2.0);         // 有理二次,点到圆心的距离精确为 2
nurbs::Curve oval   = nurbs::arc({0, 0, 0}, {5, 0, 0}, {0, 2, 0}, 0, kPi);  // 半个椭圆
Vec3   p      = spline.at(0.4);
Vec3   t      = spline.tangent(0.4);
double k      = spline.curvature(0.4);
double length = spline.length();
double near   = spline.closestParameter({2, 2, 2});                     // 最近点的参数

// 不改变形状的操作:插入节点、升阶、分割、拆成 Bezier 段
nurbs::Curve finer  = spline.withKnot(0.5);
nurbs::Curve higher = spline.elevated();
auto [left, right]  = spline.split(0.3);

// 曲面:回转、拉伸、直纹、蒙皮放样、过点阵插值
nurbs::Surface vase  = nurbs::revolve(spline, {0, 0, 0}, {0, 0, 1});     // 整圈,精确
nurbs::Surface wall  = nurbs::extrude(spline, {0, 0, 5});
nurbs::Surface skin  = nurbs::loft({nurbs::circle({0, 0, 0}, {0, 0, 1}, 2),
                                    nurbs::circle({0, 0, 2}, {0, 0, 1}, 1),
                                    nurbs::circle({0, 0, 5}, {0, 0, 1}, 3)});
nurbs::SurfacePoint s = skin.evaluate(0.25, 0.5);    // 点、一阶和二阶偏导
Vec3   n = s.normal();
double K = s.gaussianCurvature();

// 网格:闭合的曲面(球、环面、两端收在轴上的回转面)得到水密网格
TriMesh mesh = nurbs::sphere({0, 0, 0}, 2).tessellate(16, 16);
writeStlBinary(mesh, "ball.stl");

// B-Rep 的边和曲面可以精确转成 NURBS
brep::Body body = brep::makeTorus(5, 1.5);
nurbs::Surface patch = nurbs::fromFace(body, 0);

// 去掉多余的节点:同样的形状,更少的控制点;放宽容差则是近似的简化
nurbs::Curve tidy  = finer.simplified();            // 把刚插入的节点拿掉,回到 spline
nurbs::Curve light = spline.simplified(1e-3);       // 每去一个节点,曲线移动不超过 1e-3

// 求交:曲线与曲线、曲线与曲面、曲线与平面
for (const nurbs::CurveCurveHit& h : nurbs::intersect(ring, nurbs::line({-3, 1, 0}, {3, 1, 0}))) {
    // h.a、h.b 是两条曲线上的参数,h.point 是交点
}
std::vector<nurbs::CurveSurfaceHit> pierced = nurbs::intersect(nurbs::line({0, -9, 1}, {0, 9, 2}), skin);
std::vector<double> levels = nurbs::intersectPlane(spline, {0, 0, 0.5}, {0, 0, 1});
// 平面截曲面:得到截面线(这里是一个圆),每个点带着它在曲面上的 (u, v)
for (const nurbs::Section& cut : nurbs::intersectPlane(nurbs::sphere({0, 0, 0}, 5), {0, 0, 3}, {0, 0, 1})) {
    double around = cut.length();        // 2π·4
    nurbs::Curve circle = cut.curve();   // 过这些点的光滑曲线,截面线闭合时它也闭合
}
// 两张曲面相交:交线上的每个点带着它在两张曲面上的参数
for (const nurbs::IntersectionCurve& c : nurbs::intersect(nurbs::sphere({0, 0, 0}, 5),
                                                          nurbs::cylinder({0.3, 0.2, -8}, {0, 0, 1}, 2, 16))) {
    // 两条闭合的相贯线;c.points[i] == 球.at(c.uvA[i]) == 圆柱.at(c.uvB[i])
}

// STEP:B_SPLINE_CURVE_WITH_KNOTS / B_SPLINE_SURFACE_WITH_KNOTS,有理的带 RATIONAL_B_SPLINE_...
nurbs::Geometry out;
out.curves   = {spline, ring};
out.surfaces = {vase, skin};
nurbs::writeStep(out, "freeform.step");
nurbs::Geometry in = nurbs::readStep("freeform.step");
```

| 功能 | 接口 |
| --- | --- |
| 曲线数据 | `nurbs::Curve`:`degree`、`points`、`weights`、`knots`,公开的普通结构;`makeCurve` 构造并校验。节点向量必须是夹紧的(首末节点各重复 `degree + 1` 次),内部节点最多重复 `degree` 次 |
| 造曲线 | `bezier` `uniform` `line` `arc`(圆弧和椭圆弧)`circle` `interpolate(点, 次数)` `approximate(点, 次数, 控制点数)` `fromEdge(实体, 边)` |
| 曲线求值 | `at` `derivatives(t, 阶数)` `tangent` `curvature` `length` `sample` `closestParameter` |
| 保持形状的曲线操作 | `withKnot` `refined`(节点插入)、`withoutKnot` `simplified(容差)`(节点消去)、`elevated`(升阶)、`split`、`bezierPieces`、`reversed`、`reparametrised`;`compatible(曲线组)` 把几条曲线统一到同一次数和同一节点向量 |
| 变换 | `transformed(Mat4)`:任意仿射变换,包括不等比缩放(圆变椭圆、球变椭球仍然精确) |
| 曲面数据 | `nurbs::Surface`:两个方向的次数、控制点个数和节点向量,控制点 `(i, j)` 存在 `i * countV + j` |
| 造曲面 | `bezierPatch` `bilinear` `extrude(曲线, 向量)` `revolve(曲线, 轴上一点, 轴向, 角度)` `ruled(曲线, 曲线)` `loft(曲线组, 次数)` `interpolate(点阵)` `interpolateCreased(点阵, 折线列)`(沿指定的列分成几张曲面,在列上精确相接、可以有折角) `sphere` `cylinder` `torus` `fromSurface(解析曲面, u0, u1, v0, v1)` `fromFace(实体, 面)` |
| 曲面求值 | `at` `evaluate`(点和一、二阶偏导,由此得法向、高斯曲率、平均曲率)`normal` `area` `closestParameters` `isoU` `isoV`(等参线) |
| 求交 | `intersect(曲线, 曲线)`、`intersect(曲线, 曲面)`、`intersectPlane(曲线, 平面上一点, 法向)`;返回参数和交点,沿(第一条)曲线排序。两个形状重合一段时抛 `std::runtime_error` |
| 曲线网格蒙面 | `coons(下, 上, 左, 右)`:四条首尾相接的边界曲线之间的面片(Coons),方向给反了会自动掉头。`gordon(截面线组, 引导线组)`:过两族互相交叉的曲线的曲面(Gordon),每条截面线与每条引导线都要相交,曲面止于最外侧的曲线。`gordonNetwork(...)` 另外给出每条曲线在曲面上的参数(`guideU`、`profileV`)。选项 `NetworkOptions`:`tolerance` 是两条曲线算作相交的最大间距(默认尺寸的 1e-6),`fit` 是重画曲线时允许的偏差(默认尺寸的 1e-5) |
| 偏移 | `offset(曲面, 距离)`:沿法向(du×dv)等距的曲面,参数域不变;`offset(曲线, 距离, 平面法向)`:平面内的等距曲线,正距离在行进方向的右侧(逆时针的圆向外)。结果是拟合到容差以内的三次样条,`OffsetOptions::tolerance` 默认尺寸的 1e-6 |
| 延伸 | `extend(曲线, 长度, 末端还是起点, 方式)`、`extend(曲面, 哪条边, 长度, 方式)`(边:`SurfaceEdge::FirstU/LastU/FirstV/LastV`)。方式 `Extension::Natural`:按末段的多项式(有理式)原样延续,各阶导数连续,圆弧延伸后仍在圆上;`Extension::Tangent`:沿末端切向直着延伸。原来的部分形状和参数都不变 |
| 面组(壳) | `sew(若干裁剪曲面, 容差)` 把边界重合的面缝成一个 `Shell`:让相邻面沿公共边有相同的点,统一各面的朝向(封闭时朝外),`closed()` 说明是否封闭(`openEdges` 是没有对上的边段数)。`area()`、`volume()`(封闭时)、`tessellate()` 给出沿公共边连成一体、朝外的三角网格,封闭的壳得到水密网格,可以直接写 STL。`trimmed(曲面)` 把一整张曲面包成裁剪曲面 |
| 面组的拓扑与 STEP | `Shell::topology()` 给出顶点、公共边(每条边带沿边的点列)和每个面的环(边的序号与方向);`stepText(面组)` / `writeStep(面组, 路径)` 写成 STEP:封闭的面组是实体(`MANIFOLD_SOLID_BREP`),开口的是曲面模型(`SHELL_BASED_SURFACE_MODEL`) |
| 面组的布尔运算 | `unite(a, b)`、`common(a, b)`、`subtract(a, b)`(或 `boolean(a, b, BooleanOp::…)`):两个封闭面组的并、交、差,结果仍是面组,可以接着再做布尔;没有东西剩下时结果为空。`Shell::contains(点)` 判断点是否在封闭面组内部;`Shell::parts()` 把面组按连通块拆开(分开的实体体积为正,内腔为负) |
| 切下一块 | `carve(a, b)` 一次求交同时给出两部分:`rest` 是 a 去掉 b 之后剩下的,`piece` 是 a 落在 b 里面的那一块(两者体积之和等于 a)。车窗、车灯就是这样从车身上“切”下来成为单独零件的,零件之间严丝合缝。交线细分到两张曲面按各自参数取的中间点也落在同一处为止:棱柱侧壁这类参数沿直线不均匀的面被切到一半时,两边的切口才对得上 |
| 平面片与柱体 | `flat(轮廓点)` 由一圈共面的点做一张平面片(裁剪曲面);`polyline(曲线, 弦高)` 把曲线按弦高离散成折线;`prism(闭合的平面曲线, 拉伸向量)` 把轮廓拉成封闭的柱体(侧壁一张曲面加两个平面端盖),用来当布尔运算的刀具 |
| 面组的棱边圆角 | `rounded(面组, {点…}, 半径)`:对每个给出的点,把离它最近的那条棱换成半径固定的球沿棱滚出来的圆角面,两侧的面各自裁到与球相切的那条线。凸出来的棱被削掉一条材料,凹进去的棱被填上一条。目前只做“绕一整圈、两侧始终是同两张面”的棱(孔口、孔底、凸台根部、窗洞的边),有尖角的棱、中途换了面的棱会被拒绝。底层是 `fillet(曲面 a, 曲面 b, 半径, 种子, 是否闭合)`:沿一条已知的线(棱)逐处把球放下去,比在两张曲面上到处找球能放的位置快得多 |
| 面组的变换与镜像 | `Shell::transformed(矩阵)`,以及 `translated`、`rotated(点, 轴, 角)`、`scaled`、`mirrored(法向, w)`;镜像后各面自动翻面,外侧仍然朝外。`symmetric(半边, 法向, w)` 把半边和它的镜像合成一个面组:半边可以是开口的(落在对称面上的边与镜像对上),也可以是封闭的(落在对称面上的面会留在内部,自动去掉)。`Shell::centroid()` 质心,`Shell::bounds()` 包围盒 |
| 装配 | `Assembly`:`add(名字, 面组, 颜色)` 加零件,`place(零件, 矩阵, 名字)` 摆放一次(同一个零件可以摆多次,矩阵可以带镜像——右轮是左轮的镜像);`placed(i)` 取就位后的面组;`volume()`、`centroid()`、`bounds()`、`area()`、`tessellate()`;`interference(i, j)` 两个实例重叠的体积,`interferences()` 列出所有相互干涉的实例对。`stepText(装配)` / `writeStep` 写出带装配结构的 STEP:整体一个产品、每个零件一个产品、每次摆放一个带位置的引用(`NEXT_ASSEMBLY_USAGE_OCCURRENCE`),面带零件的颜色 |
| 过渡面 | `blend(曲面 a, a 的哪条边, 曲面 b, b 的哪条边, 选项)`:从 a 的一条边到 b 的一条边的曲面,在两头都与原曲面相切(G1)。`BlendOptions::tensionA/B` 控制离开每张曲面后先顺着走多远再拐(1 为匀称,大则饱满),b 的边方向相反时自动掉头 |
| 圆角 | `fillet(曲面 a, 曲面 b, 半径, 选项)`:半径固定的球贴着两张曲面滚出来的圆角面,每一段返回一个 `Fillet`:曲面 `surface`(u 沿圆角,v 从 a 到 b 是一段圆弧)、两条接触线 `onA` `onB` 及其在原曲面上的参数 `uvA` `uvB`(可以直接交给 `split` 去裁原曲面)、是否闭合。`FilletOptions::flipA/flipB` 选球在每张曲面的哪一侧(默认在法向 du×dv 所指的一侧) |
| 裁剪曲面 | `split(曲面, 交线或截面线)` 沿交线把一张曲面分成若干块 `TrimmedSurface`(原曲面 `surface` + 参数域里的外环 `outer` + 若干内环 `holes`);`split(曲面, 交线, false)` 用于求交时排在第二的那张曲面;也可以直接给参数域里的折线 `UvPath`。每一块有 `contains(u, v)`、`outline(第几个环)`(环在空间里的点)、`area()`、`tessellate(每段几格)`(贴合边界的三角网格)。`cutsOf(曲面, 交线)` 只取交线在参数域里的折线,可以把几次求交的结果合起来再分 |
| 曲面与曲面的交线 | `intersect(曲面 a, 曲面 b, 选项)` 返回若干条 `IntersectionCurve`:点 `points`、在两张曲面上的参数 `uvA` `uvB`、是否闭合 `closed`,以及 `length()` 和 `curve(次数)`。交线在离开任一张曲面的地方结束,方向沿 (a 的法向)×(b 的法向)。选项与截面线相同,`cellsPerSpan` 是在 a 上搜索的疏密 |
| 截面线 | `intersectPlane(曲面, 平面上一点, 法向, 选项)` 返回若干条 `Section`:按顺序排列的点 `points`、每个点在曲面上的参数 `uv`、是否闭合 `closed`,以及 `length()` 和 `curve(次数)`。选项 `SectionOptions{tolerance, cellsPerSpan}`:相邻两点的连线偏离真实截面线不超过 `tolerance`(默认是曲面尺寸的百万分之一);搜索时每个节点区间分成 `cellsPerSpan` 格(默认 16) |
| 未夹紧的节点 | `fromUnclamped(次数, 控制点, 节点, 权)`(曲线和曲面各一个):接受任意不减的节点向量,例如别的系统给出的周期样条,返回参数范围相同、节点夹紧的同一条曲线 |
| STEP | `nurbs::stepText` `writeStep` `parseStep` `readStep`,操作对象是 `nurbs::Geometry{curves, surfaces}`;读入时取出文件里所有的 B 样条曲线和曲面(包括别的系统导出的实体里面和边下面的那些,不含裁剪关系) |
| 曲面操作 | `withKnotU/V` `elevatedU/V` `transposed`(交换 u、v,法向反过来)`transformed` `tessellate(每段 u 格数, 每段 v 格数)` |
| 曲面的切分 | `splitU(u)` `splitV(v)`(切成两半,各自保留原来的参数)`patch(u0, u1, v0, v1)`(取中间一块)`bezierPatches()`(按节点拆成 Bezier 片,共 `spansU() × spansV()` 片,v 方向先变) |
| 曲面的节点与参数 | `refinedU/V(节点表)` `withoutKnotU/V(节点, 次数, 容差)`(只有每一排控制点都用不着这个节点才能去掉)`simplified(容差)` `reversedU/V()`(一个方向倒过来,法向反过来)`reparametrised(u0, u1, v0, v1)` |

所有算法都在齐次坐标 (wx, wy, wz, w) 上进行:有理曲线在那里就是普通的 B 样条,节点插入、升阶、插值和张量积的规则原样适用。升阶是在升阶后的样条空间里按 Greville 点做一次配点求解——原曲线本来就在那个空间里,所以结果是精确的(到舍入误差)。长度和面积用每个节点区间上的 16 点高斯求积,并把区间对半(曲面是四等分)细分到两级结果一致为止;只用一遍的话,单段高次曲线(例如 FreeCAD 把椭圆转成的 14 次多项式曲线)的长度只有三四位有效数字。

求交用的是细分:控制点的包围盒不相交的两段一定不相交(凸包性质),相交的就把较大的一段对半分,直到两段都足够小,再用牛顿法(相切处用带阻尼的最小二乘)收敛到交点,最后去重。所以它不需要初值,也不会漏掉包围盒能分辨的交点。

平面截曲面的做法不同:点到平面的有向距离是 (u, v) 的一个函数,截面线就是它的零线。先在参数域的网格上求这个函数的值(每个节点区间 16 格),哪条网格边两端异号,就在这条边上用带保护的割线法把零点求到 1e-12;每个格子里把零点两两连起来(四条边都有零点时看格子中心的符号决定怎么连),顺着连成折线。然后在相邻两点之间不断插入中点(用牛顿法落回截面线上),直到弦与曲线的偏差小于容差。最后把在空间里首尾重合的折线接起来——截面线跨过回转面的接缝、或者穿过球的极点时,在参数域里是断开的。这样每个点都精确地既在曲面上又在平面上,拓扑(几条、是否闭合)由网格决定,精度由后面的加密决定。球被过极点、过接缝的平面截,圆柱被含接缝母线的平面截,环面被各个方向的平面截,马鞍面被过鞍点的平面截,都在测试里。

两张曲面相交用同一个框架,只是点的来源不同:在曲面 a 的参数域上画一张网格,每条网格线是一条空间曲线,用上面的曲线–曲面求交去戳曲面 b,得到交线上的点,每个点落在 a 的一两个格子的边上;交线离开 b 的地方不在网格线上,所以再用 b 的四条边界曲线去戳 a,得到落在格子内部的端点。然后在每个格子里把点两两连起来(多于两个点时,取连线方向与交线方向 (a 的法向)×(b 的法向) 最一致的配对),顺着连成折线,在相邻两点之间插中点——这里的中点用四个未知数的牛顿法落到两张曲面上,并限制在两点连线的中垂面内——直到弦的偏差小于容差,最后把在空间里首尾相接的折线接起来。网格线特意不放在节点和等分点上(每格偏移 0.382),免得对称的形状让交线正好穿过网格的结点。交线擦过一条网格线又折回时,同一条格边上会有两个靠得很近的点:先连只有两个点的格子,再连多点的格子,并且不让同一对点在相邻两格里各连一次。测试里球–球、球–圆柱、粗细圆柱相贯、环面与球和圆柱、两张自由曲面,都是两张曲面互换先后各算一遍,条数相同、总长一致;能算出解析结果的(圆、纬线圆、圆弧)对到了容差以内,自由曲面与平面片的交线和上一段的平面截面结果对照过。

曲线网格蒙面用的是 Gordon 的构造:曲面 =(过所有截面线的蒙皮)+(过所有引导线的蒙皮)−(过所有交叉点的插值曲面),三者在相同的参数上插值,前两者各自的偏差正好被第三者抵消;四条边的 Coons 面片就是两条截面线、两条引导线的特例。前提是同一族曲线在同一个参数值上到达同一条交叉曲线:非有理、而且交叉点落在相同参数比例上的曲线原样使用,曲面精确地通过它们;否则(各画各的曲线、圆弧等有理曲线、超出最外侧曲线的部分)先找出所有交叉点,用单调三次插值把每条曲线的参数对齐到公共的交叉参数上,再按这个参数重新采样、插值成三次样条,采样数自动加倍直到新曲线离原曲线不超过 `fit`。测试里:四条直线边得到双线性面片;一条曲线沿另一条平移所得的面被精确重现;从一张已知曲面上取 3×3、5×5、9×9 条等参线,每条都精确落在结果上,结果与原曲面的偏差逐次下降;各自独立画出、参数互不相同、有的反向、有的超出边界的 4×4 条曲线,曲面仍然通过它们。

样条的等距线(面)一般不再是样条,所以偏移是拟合出来的:在原来每个节点区间里再细分若干段,在这些节点的 Greville 点上取真正的等距点(曲面上是 S + d·n),插值成三次样条,再到相邻插值点的中间去量偏差,不够就把细分数加倍。原曲面不够光滑的节点处(比如球和圆柱的二次有理表示,节点处只有一阶连续)给拟合曲面放三重节点,让它能跟着拐。球的极点没有法向,取往里挪一点点处的法向。偏移距离超过曲率半径时等距面会翻折,这里通过比较拟合面与原曲面的法向来发现并报错。延伸则是精确的:自然延伸是把末段单独取成 Bézier 段(必要时先插入节点、事后再删掉),用 de Casteljau 算法在参数大于 1 处外推,全部在齐次坐标里做,所以有理曲线也对;切向延伸是在末端接一段各控制点等距排在切线上的直段。

过渡面在横向是一段三次 Bézier:四排控制点分别是 a 的边、a 的边沿“离开 a 的方向”挪出一段、b 的边沿“离开 b 的方向”挪出一段、b 的边,其中离开方向取在各自的切平面内并垂直于边,挪出的距离是两边间距的三分之一乘以张力,所以两头的切平面与原曲面相同。圆角用的是滚球法:球心到两张曲面的距离都等于半径,所以球心轨迹就是两张偏移曲面的交线;偏移曲面与原曲面参数相同,交线上每个点带的参数直接给出球在两张曲面上的接触点。每个截面是一段圆弧,用二次有理 Bézier(两个接触点、两条切线的交点、权 cos 半角)精确表示,沿轨迹方向再把这三排点和权插值成样条,取的站点自动加密到其余站点也落在容差内。测试里:地面与墙之间得到四分之一圆柱,接触线把地面精确分成 25 和 15 两块;立在平板上的圆柱脚下得到一圈环面,被圆角盖住的圆盘面积是 π·2.5²;两张自由曲面之间的圆角,两条边分别落在两张曲面上并与之相切,横截面三点定圆的半径等于给定半径。

面组的缝合分三步。先把每个环加密:曲面在两点之间离开弦超过容差一半的地方、以及两点间距超过“每段 8 格”网格边长的地方都加点。再让每一段边界收下别的环(包括同一张面的另一条边,比如球和圆柱的接缝)落在它上面的点,这样公共边两侧的点列一致。最后把所有环上的点按容差合并,数每一小段被几个面用到:正好两次是缝上了,否则算开口;相邻两个面沿公共边的走向应当相反,据此传播出一致的朝向,封闭时再让体积为正。出网格时各面的边界点原样保留、只加密内部(而且靠近边界的三角形不会比边界更细,否则会被压成贴在边界上的薄片),再按容差合并顶点。球的极点是一整条边缩成的点,接缝两侧贴着极点的三角形会成对地重合(同样三个顶点、方向相反),它们不围出任何东西,成对删掉。体积不是从网格算的,而是在各面的参数域三角形上积分 (1/3)∫ S·(S_u×S_v),所以与网格疏密无关。测试里:六块平板缝成箱体(体积 24、面积 52 精确);一整张球面自己缝自己;圆管被两块平板截出的一段加两个圆片缝成罐子,体积 πr²h;两个球互相切出的球冠(跨过球的接缝,各分两半)缝成透镜体,体积与球冠公式一致;这些的网格都是水密的。

面组的拓扑是从缝合后的环里认出来的:把所有环上的点按容差合并后,一个点连着的边段数不是 2(三张面交汇处、接缝的端点)或者环在那里拐了 25° 以上的,就是顶点;两个顶点之间的一串点是一条边,两个面走过同一串点(一正一反)就共用这条边;闭合曲面的接缝是同一张面正反各用一次的一条边;缩成一点的边(球的极点)不算边。写 STEP 时每张面是它的 B 样条曲面(闭合方向如实标出)加上各个环,每条边是过它那串点的三次样条。用 FreeCAD(OpenCASCADE)无界面读回来核对过五个例子——箱体、整球、罐子、透镜体、带孔平板:全部判为合法,实体与封闭壳、面边点的数目都对,箱体和透镜体的面积、体积与这里算的一致到 1e-5;整球和罐子在 FreeCAD 里面积偏大 0.17%,那是它对有理 NURBS 面的快速积分不准(它把自带的圆柱转成 NURBS 后同样偏大),对读回的面取细网格量出的面积是 50.26458 和 62.83182,与精确值相符。

面组的布尔运算分四步。一、两边的面两两求交(先用包围盒排除离得远的),交线上只留同时落在两张面有效区域里的部分。二、每张面沿落在它上面的这些线分块:线的端点落在面的边界上就接到边界上,几条线在面内交汇(比如球面被箱体的三个面切出的三段弧)就把相近的端点并成一个;然后把边界和这些线看成一张平面图,绕着每一块走一圈(块在左手边,每到一点取顺时针方向的下一条路)把各块认出来,没连上的线头先去掉。三、每一块取一个内部点,用对方网格的环绕数(各三角形对这点所张立体角之和)判断它在对方的里面还是外面:并集留各自在对方外面的块,交集留在对方里面的块,差集留 a 在 b 外面的和 b 在 a 里面的,后者朝向反过来。四、把留下的块缝起来;朝向不由缝合决定而是由来源决定,所以内腔的壁朝里,体积自然是负的。为了让交线两侧的面缝得上,求交的加密多了一条准则:不只是空间里的弦高,参数域里两点连线的中点在两张曲面上的像也都要贴着弦——在球的极点附近,参数域的直线在空间里弯得厉害,只看弦高的话两张面各自的“同一条边”会差出容差。测试里有精确值的例子:错开的两个箱体(并 41.331、交 6.669、差 17.331,精确到 1e-9)、球穿过箱体顶面(球冠公式)、两个球(透镜体公式)、球整个在箱体里(差集是带内腔的实体)、互不相交、以及在同一块料上连做五次:钻通孔、切角、角上加球、横开一条穿过孔的槽、锯成两半,体积都与公式一致到 1e-4,网格水密。写出的 STEP(带内腔的写成 `BREP_WITH_VOIDS`,几个分开的实体各写一个)用 FreeCAD 读回,26 个结果全部判为合法的封闭实体。

为了让布尔运算在整车这样的模型上站得住,另有三处保证。一、曲面求交追踪交线时,偶尔会在交线急转弯的格子里把线跟丢,留下一个悬在两张曲面内部的线头;交线不可能在两张面的内部凭空结束,所以求交最后会把相距不超过一两个格子的悬空线头两两接上(或把一条线自己的首尾接上)。二、带孔的面三角化时,每个孔要用一条“桥”接到外环上;桥的另一端取外环上离孔最近、而且连线不穿过任何环的点(逐条边验证过可见),不再靠射线猜。三、三角化之后核对三角形的总面积等于外环面积减去各孔面积,对不上就报错,不会悄悄给出错误的面积和体积。四、两张面以很尖的角度相交成一条棱(比如车头端面与蒙皮,夹角只有几度)时,靠近棱的地方两张面的间距小于容差;横切过这条棱的面在那里收成一个比容差还细的尖,它的环沿一张面走到尖端、再沿另一张面经过同样的点走回来。缝合时这种不围住任何面积的“毛刺”会被去掉,否则那一小段边会被数四次,面组缝不上。

缝合时“靠得够近的点算同一个点”是成串传递的:甲挨着乙、乙挨着丙,三者就是一个点。从大件上切下来的小件沿用大件的容差(整车约 0.5 毫米),它的某个环如果画得比容差还密(比如每 0.8 毫米一个点的圆),整个环会被当成一个点——这块面就没有了边,面组照样算“封闭”,写进 STEP 却少了一张面。现在一组点最多长到六倍容差宽,环不会再整个缩掉。

带尖角的轮廓做成柱体(`prism`)时,每一段光滑的轮廓各出一张侧面;整圈一张面的话,面在尖角处有折痕,交线追不过折痕。两张平面相交是一条直线,只由两个端点给出;这两个端点在参数上可以相隔一整张面,原来这样的一步会被当成“跨过了闭合曲面的接缝”而丢掉。现在只有当参数中点处的曲面远离两端点连线的中点时才算跨缝(跨缝时它在曲面的另一侧,直线上它就在中点)。

棱边圆角的做法:沿棱每隔四分之一半径取一处,在垂直于棱的平面里把球放下去——解一个四元方程组(球心到两张曲面的距离都等于半径,球心在该平面内),初值取直角墙角里球该在的位置;棱上的点稀的地方平面会歪,球落到了前一处的后面就丢掉这一处;然后在相邻两处之间取中点再放一次,切点偏离弦超过容差就继续对分。圆角面是通过各处那段圆弧(有理二次曲线)的蒙皮:先取少数几处,在相邻两处之间把偏得最多的那一处加进去,直到所有各处都在容差以内,所以节点只密在球的轨迹拐弯的地方。两侧的面沿切点连成的线切开,丢掉挨着棱的那一条,与圆角面缝合。曲面求交得到的圆角(`fillet` 的另一个形式)现在也做同样的对分加密:原来只在球心轨迹上控制误差,切点在曲面急弯处会偏出零点几毫米。

面组的变换只动曲面的控制点,参数域里的环不变,所以缝合关系原样保留,不用重新缝;行列式为负(镜像)时把每张面的朝向标记取反。质心和体积一样是曲面上的积分(每个坐标的平方的一半乘以法向的对应分量),并且从面组自己的一个点量起,离原点远也不丢位数。装配里每个零件只存一份,实例只是“零件号 + 矩阵”;体积和质心按矩阵的行列式和仿射变换直接换算,不必把几何复制一遍。干涉检查就是两个就位面组的交集体积,先用包围盒排除。写 STEP 时,刚体摆放的实例共用一个零件产品,用坐标系对坐标系的变换定位;带镜像或缩放的摆放没法用坐标系表达,就把变换后的几何单独写成一个产品。用 FreeCAD 读回一个五件的小车(半边车身镜像成整体,四个轮子,右侧两个是镜像):读成一个装配、五个合法实体,名字都在,各实体的位置、包围盒、体积(取细网格量)与这里一致。

缝合里判断“两个点是不是同一个点”原来是来一个并一个,同一条边上相邻很近的两个点,可能被一张面并掉而另一张面没并,公共边就对不上。现在先把所有环上的点一次分好组(互相在容差内连成串的算一组),缝合、拓扑、网格三处查的是同一份分组。

裁剪曲面就是“原曲面 + 参数域里的几个环”。分块的做法:闭合的交线自己成环;不闭合的交线两端都在参数域的边界上,于是沿边界逆时针走,遇到交线的端点就拐进去、走到另一端再接着沿边界走,每一圈就是一块的外环;闭合环则是它里面那一块的外环、同时是包住它的最小那一块的内环。闭合曲面(球、圆柱)的接缝算作边界,求交时已经在接缝两侧各留了一个点,所以跨过接缝的交线在参数域里正好断成两段。三角化是先把内环用“桥”并进外环、切耳朵,再反复“翻转对角线(朝 Delaunay 方向)+ 对分过长的边”;只切耳朵的话边界上会是一把把细长的三角形,在曲面上面积反而偏大(Schwarz 灯笼),翻转之后网格面积随加密从下方收敛到积分面积。测试里:平板钻圆孔,圆片面积 4π、带孔板面积 100−4π;球被平面截出的球冠面积 2πrh;圆管斜穿过球面(交线跨过球的接缝),球面和圆管各自的碎块面积加起来等于整张曲面,每一块的网格都完整地落在圆管的一侧。

命令行也认识只含 NURBS 的 STEP 文件(文件里没有实体而有 B 样条曲线或曲面时):

```sh
./build/cad out/freeform.step                    # 列出每条曲线和每张曲面:次数、控制点数、长度或面积
./build/cad out/freeform.step -o freeform.stl    # 曲面取网格(--segments 控制疏密)
./build/cad other.step -o clamped.step           # 读入(周期样条换成夹紧的)再写出
```

与 FreeCAD 对照(需要装有 FreeCAD;`--samples` 把每条曲线、每张曲面的采样点和导数写成 JSON,脚本让 FreeCAD 独立读同一个文件后逐点比较):

```sh
./build/cad out/freeform.step --samples /tmp/samples.json
CAD_STEP=$PWD/out/freeform.step CAD_SAMPLES=/tmp/samples.json \
    /Applications/FreeCAD.app/Contents/Resources/bin/freecadcmd tools/verify_freecad.py
```

## 示例:一架原创战斗机

`examples/fighter.cpp`(目标 `cad_fighter`)是一架为这个示例设计的单座双发战斗机,不照任何真实机型:前机身带硬折边的机身(23 个超椭圆断面)、气泡座舱盖(气泡实体减去机身)、两侧进气道(从机身上切下)、双三角翼(沿翼展 10 个 NACA 四位数翼型放样,后缘留 0.8% 弦长的钝边,襟翼和副翼从机翼上切下)、向外倾斜 20 度的双垂尾、全动平尾、两个挖空的旋转体尾喷管、四枚挂在挂架上的导弹(弹体旋转体并上十字形弹翼)、起落架。长约 18.3 米,翼展 10.4 米,23 种零件、30 个实例。

```
./build/cad_fighter 输出目录           # 约一分钟;写出 fighter.step、fighter.stl、三张 PNG 和 fighter_showcase.mp4
./build/cad_fighter 输出目录 --film    # 另外输出建模全过程的动画 fighter_film.mp4 和字幕时间表
```

`fighter_showcase.mp4` 是成品的展示视频:镜头绕飞机转一整圈,忽高忽低、略微推近,地面上有飞机的影子(`showcase.hpp` 里的 `castShadow`:按固定的太阳方向把网格投到地面上、模糊边缘,再在每个像素视线与地面的交点上取暗度)。

## 示例:一辆奔驰轿车

`examples/benz.cpp`(目标 `cad_benz`)用上面的 NURBS 功能从头搭出一辆奔驰三厢轿车,尺寸取自公开数据:长 4882、宽 1820(不含后视镜)、高 1461、轴距 2954 毫米。

```
cmake --build build --target cad_benz
./build/cad_benz 输出目录            # 约三分钟;写出 benz.step、benz.stl 和三张 PNG
./build/cad_benz 输出目录 --draft    # 约两分钟:轮辋不倒圆角,网格更粗,改外形时试看用
./build/cad_benz 输出目录 --film     # 另外输出建模全过程的动画 benz_film.mp4(需要 ffmpeg)和字幕时间表
swift tools/film_captions.swift 输出目录/benz_film_captions.tsv 字幕图片目录 1280   # 把中文字幕画成图片(macOS)
python3 tools/film_compose.py 输出目录/benz_film.mp4 输出目录/benz_film_captions.tsv 字幕图片目录 benz_build.mp4
```

做法:沿车长取 27 个断面(顶线、底线、半宽、方圆程度、侧窗内倾各是一条沿车长的曲线),每个断面是一条超椭圆,蒙成半边车身的一张 NURBS 曲面,加上端面缝成半边,`symmetric` 镜像成整车实体;用圆柱 `subtract` 出四个轮拱;再用 `carve` 依次切下前后侧窗(中间留出 B 柱)、前风挡、后窗、车门、发动机盖、行李箱盖、两个前灯、两个尾灯、格栅和前后保险杠,各自成为单独的零件(每侧的车门先整块切下,再一刀分成前门和后门,两扇门之间没有缝隙);玻璃是 8 毫米厚的薄片:把断面向内收 8 毫米再蒙一个“里层车身”,窗洞里切下的块减去它,剩下的就是玻璃;座舱也是这样来的——两个轮拱之间、向内收 45 毫米的“里层车身”从车身里减掉,与窗洞、门洞相通;轮胎和轮辋由一个回转体用 `common` / `subtract` 分开,轮辋外侧再减去五个凹窝留出五根轮辐,凹窝的口沿和底边用 `rounded` 倒 4 毫米圆角,一个零件摆四次(右侧是镜像);后视镜是压扁的球减去车身。最后是一个 21 种零件、28 个实例的装配,每个实例都是封闭实体,STEP 文件用 FreeCAD 核对过(每个零件都合法且封闭,外形 4882 × 2022 × 1461)。车身与切下的各块体积之和同切之前相差不到万分之一。

需要说明的是:这是按公开的外形尺寸和照片比例做的造型,不是原厂数据,曲面也没有达到 A 级曲面的质量——车身蒙皮沿肩线分成上下两张曲面(`interpolateCreased`),在线上精确相接、有折角:从前轮拱到尾灯,线以下的侧面紧贴着线向里收进最多 14 毫米、再往下逐渐回到原来的面,车头一段这条线只是两张面的分界、随发动机盖落下;发动机盖上的两条筋也是这样做的:蒙皮在顶上再沿一条线分开(从格栅两侧往后、到风挡根部张开),线外侧的盖面紧贴着线落下最多 7 毫米,中间就鼓成一块;过了发动机盖,这条线只是两张面的分界;车门下部还有一条从前轮拱后面向后轮拱抬起的门槛线,线以下向里收进最多 10 毫米。蒙皮因此一共是四张面(门槛线、肩线、筋线三条折线),车身宽 1819.8,车门、发动机盖、行李箱盖、保险杠是从车身上切下来的实心块(没有窗框、把手和内板;车门有一部分伸进座舱),车灯、格栅、格栅中间的圆徽和徽上的三叉星(尖端削平成 5 毫米宽)、四个车门把手(只是与车门齐平的一条,没有凹坑)是按从正前、正后或侧面看到的轮廓向车身里推出来的块(前灯细长、内侧收窄,格栅下宽上窄,尾灯是尖端朝内的扁三角),只取了大致样子,没有灯内的结构和格栅的纹理;车头车尾的轮廓线(车头较高较直、车顶在前排上方最高然后一路落到短而高的行李箱盖)同样只是照着样子画的;车头和车尾不是平面:最后几厘米里断面排得很密,顶往下、底往上、两侧往里一起收,从上面、侧面看都是圆过去的,只在最前、最后留下一小块平面;座舱只是一个空腔,没有内饰,也没有底盘和发动机舱;玻璃和座舱壁的厚度是按断面内收得到的,只是近似均匀。刀具的位置有几处是为了避开“面贴着面”而特意错开的(见已知限制)。


## 示例:复原 NIST 的公开测试零件 CTC-02

`examples/nist_gearbox.cpp`(目标 `cad_nist_gearbox`)用这个内核复原了美国国家标准与技术研究院(NIST)公开的 CAD 测试模型 “PMI Complex Test Case 2”(CTC-02):一个带拔模斜度的铸造齿轮箱壳体,680 × 860 × 400 毫米,原件有 664 个面。NIST 声明这些测试模型可以不受限制地使用,下载地址是 <https://www.nist.gov/el/systems-integration-division-73400/mbe-pmi-validation-and-conformance-testing/download-free-cad>,几何在压缩包的 `AP203 geometry only/nist_ctc_02_asme1_rc.stp` 里。

```
cmake --build build --target cad_nist_gearbox
./build/cad_nist_gearbox 输出目录                              # 约十五分钟;写出 nist_gearbox.step、.stl、三张 PNG 和 nist_gearbox_showcase.mp4
./build/cad_nist_gearbox 输出目录 --reference ctc_02.stl       # 另外和原件比较(原件先用 FreeCAD 导出成 STL)
./build/cad_nist_gearbox 输出目录 --film                       # 另外输出建模过程的动画和字幕时间表
```

图纸上标注的尺寸很少、注明其余以模型为准,所以每个尺寸都是从 NIST 的 STEP 文件里量出来的(逐个读面的类型和参数,再沿几个方向剖切)。程序本身不读那个文件来造型,而是用这些数字一步步建出来:俯视轮廓(八段直线、R25 圆角)四壁 2° 拔模拉伸成外壳;两端 3° 锥台的轴承座凸台(R10 圆角);两侧 3° 拔模的椭圆凸台;四个带缺口、底面 5° 斜面的安装耳(底面锪平 R30、通孔 R11);底部凸台和中间的窗口;削平顶面;轮廓内缩 40 挖出内腔;两端和两侧的阶梯孔;底板上的圆角长槽加 R60 圆孔;窗口外圈宽 8、深 8 的密封槽;最后是 74 个带 118° 钻尖的盲孔(顶面 30 个、定位销 2 个、底部 22 个、两侧凸台各 10 个)。结果是一个 239 个面的封闭实体,FreeCAD 读入为合法实体。

和原件比较(`--reference`,两边都是网格,逐点量到对方表面的距离):复原件体积 47,400,501 mm³,比原件的精确体积 47,847,994 mm³ 小 0.94%;复原件表面上 93.6% 的点离原件不到 0.1 毫米,平均 0.13 毫米;原件表面上 74.3% 的点离复原件不到 0.1 毫米、81.8% 不到 0.5 毫米,平均 0.36 毫米。差别集中在没做出来的地方:外壳底边的 R25 圆角、内腔底部的 R25 圆角、侧面凸台根部的 R10 圆角、安装耳和底部凸台的各处小圆角(`rounded` 目前只能倒“绕一整圈、两边始终是同两个面”的边,这些边不满足,程序会打印跳过的原因);端面上刻的 “NIST” 字样没有做;安装耳下的锪平面原件是在斜底面上切出缺口,这里提高了 1.5 毫米、留在耳片里面(同一个斜面上切两次这样的缺口,目前布尔运算还合不拢)。

`nist_gearbox_gaps_top.png` 和 `nist_gearbox_gaps_bottom.png` 是按距离着色的原件(绿色 < 0.1 毫米,依次到红色 > 5 毫米),`nist_gearbox_pair.png` 是原件(灰)和复原件(蓝)并排。

做这个例子时修了内核的一个错误:两张曲面求交线时,搜索是沿一张曲面上的网格进行的,原来总是用第一张面的网格;一块大平板上打一个小孔时,孔比平板上网格的一格还小,交线会漏掉或者接错,孔就合不拢。现在网格放在格子更细的那张面上(测试 `nurbs_small_hole_in_wide_plate`)。

## 示例:读入大型开源装配体 OLSK Large CNC

`nurbs::importStep(path, sag)`(`src/step_assembly.cpp`)把其他 CAD 系统写出的 STEP 装配体(AP203、AP214、AP242)读成 `nurbs::Assembly`:产品树(`NEXT_ASSEMBLY_USAGE_OCCURRENCE` 加 `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` 的变换、`MAPPED_ITEM`)展开成零件和带位姿的实例,长度换算成毫米,颜色取自实体或面上的 `STYLED_ITEM`。每个面变成它所在曲面(平面、圆柱、圆锥、球、圆环、B 样条)的精确 NURBS 片,用沿边(直线、折线、圆、椭圆、B 样条)取点的环裁剪,弦高不超过 `sag`;接缝边、极点和绕整圈的面(包括封闭的样条面)都能处理。每个实体按自己的情况选缝合公差:要盖得住文件里边偏离面的距离,又要小于最短的边;窄的合不拢时再试宽的,取开口最少的那个。结果里有统计:实体数、合不拢的实体、读不出的面,以及逐条的原因。

`examples/step_import.cpp`(目标 `cad_step_import`)读任意 STEP 装配体,打印统计,重新写出 STEP 和 STL,输出四个方向的图、零件逐个落位的组装动画(`_assembly.mp4`)和绕一圈的展示视频:

```
cmake --build build --target cad_step_import
./build/cad_step_import 输入.step 输出目录 名字 [弦高] [--y-up]   # --y-up:文件以 y 轴朝上时转正
```

试读的是 Open Lab Starter Kit 的 OLSK Large CNC(<https://github.com/Open-Lab-Starter-Kit/OLSK-Large-CNC>,`OLSK_Large_CNC_V1/cad/OLSK-Large-CNC-V1.step`,75 MB,CERN-OHL-W-2.0 许可)。FreeCAD 读原文件得到 967 个实体、28,009 个面、体积 107,489,691 mm³。本内核读出 966 个零件、966 个实例,28,009 个面全部读出,960 个实体闭合,闭合部分体积 104,297,418 mm³;5 个实体有少量边合不拢(一根滚珠丝杠、两个锁紧螺母、一个 M8 螺母、一个线夹),1 个实体因一个面三角化失败而缺失。读入约 3 分钟,整套输出(含两段视频)约 30 分钟。重新写出的 STEP 由 FreeCAD 读入为 975 个实体,全部合法,体积 104,278,426 mm³,和本内核算的相差 0.02%。

## 示例:倒角、圆角、拔模和抽壳的零件陈列

`examples/features.cpp`(目标 `cad_features`)用精确 B-Rep 的修饰特征造两组原创零件,每一步都检查实体合法并打印精确体积,然后把零件分前后两排交错摆在地上(后排的落在前排的空当里,从前面看互不遮挡),输出特写拼图、总览图、俯视图、绕一圈的视频和 STEP/STL:

```
cmake --build build --target cad_features
./build/cad_features 输出目录                  # 约两分钟
./build/cad_features 输出目录 --only gear      # 只造一个零件,看它每一步
```

第一组(`features_*`)十个:拔模抽壳的托盘、圆角倒角的轴承座、六角螺母、阶梯轴、全圆角块、拔模抽壳的杯子、放样抽壳的料斗、扫掠抽壳的弯管、12 齿旋钮、L 形电机支架。第二组(`masterpieces_*`)六个多特征叠加的零件:压铸散热器(15 片散热片拔模 1°、片根圆角、片顶倒角、沉头孔)、注塑外壳(圆角、拔模、抽壳、十字加强筋、螺丝柱和盲孔、散热槽)、24 齿渐开线直齿轮(两面减重环槽、槽底圆角、减重孔、键槽,2340 个面)、12 片后弯叶片的离心叶轮(2004 个面)、飞轮(辐板根部圆角、减重孔、全部倒角)、开槽螺母。

布尔运算目前只接受交线是直线或圆的情形,所以斜面和圆柱、倒角锥面和开槽平面这样会交出椭圆或双曲线的组合要在设计上避开(散热器只拔长边侧壁,开槽螺母的冠顶不倒角,等等);程序遇到做不了的一步会打印原因并跳过。

## 示例:两级行星减速伺服电机总成

`examples/gearmotor.cpp`(目标 `cad_gearmotor`)是一台原创的减速伺服电机,270 个零件,每个都是精确 B-Rep 实体:

- 电机:方形机壳(圆角、20 条散热槽、拉杆槽)、两端端盖、24 槽定子和两端绕组、嵌 8 块磁钢的转子、电机轴、两个深沟球轴承(内外圈带滚道,滚珠)、60 缝编码盘和编码器罩(抽壳)、4 根拉杆和螺母、带盖和 4 个螺钉的接线盒(抽壳)、电缆密封头和扫掠成的电缆、铆在侧面的铭牌;
- 齿轮箱:第一级 18 齿太阳轮、3 个 21 齿行星轮、60 齿内齿圈(模数 2),第二级 12 齿太阳轮、4 个 18 齿行星轮、48 齿内齿圈(模数 2.5),齿形都按渐开线算出并按装配条件转到正确相位,齿边全部倒角;两个行星架(第二级和输出轴一体)、行星销、带加强筋的两段壳体、输出端盖、两个输出轴承和隔套、油封、键;
- 32 组法兰螺栓(内六角螺钉、垫圈、螺母)、两个底座和地脚螺钉、吊环。

总传动比 (1 + 60/18) × (1 + 48/12) = 21.7。共 25,090 个面;FreeCAD 读入输出的 STEP 得到 270 个实体,全部合法,面数和体积(6,767,647 mm³)和本内核算的一致。

```
cmake --build build --target cad_gearmotor
./build/cad_gearmotor 输出目录      # 建模约 2 分钟,连同图和两段视频约 4 分钟
```

输出 `gearmotor.step`、`gearmotor.stl`,外观图(前后两面)、剖视图(把朝向观者的上方四分之一从壳体类零件上真正布尔切掉,齿轮、轴、滚珠保持完整)、爆炸图、齿轮系和电机内部特写,零件依次飞入就位的组装动画 `gearmotor_assembly.mp4`,和绕剖开的总成一圈的 `gearmotor_cutaway_showcase.mp4`。

做这个例子时改进了布尔运算的速度:平面被切分时,另一个实体上的每个平面与它的交线以前都延长成贯穿整个面的直线,一个面碰上几百个齿面时交点数按平方增长(内齿圈倒角一步算了半个多小时);现在每条交线只取它所在那个面的包围盒内的一段,线段悬空的端点不再当作切分点。`cad_features` 里 16 个零件每一步的体积和改动前逐位相同,整台减速电机建模从半小时以上(卡在一个内齿圈上)降到约两分钟。

## 自由曲面实体(NURBS 面的 B-Rep)

`brep::Body` 的面可以落在 NURBS 曲面上,边可以落在 NURBS 曲线上(`SurfaceType::Spline`、`CurveType::Spline`)。这样的实体和解析曲面的实体一样可以检查拓扑、算质量属性、离散成水密网格、做刚体变换、读写 STEP(`ADVANCED_FACE` 落在 `B_SPLINE_SURFACE_WITH_KNOTS` 上,是真正的 `MANIFOLD_SOLID_BREP`,不再只是裸曲面)。

```cpp
#include "cad/cad.hpp"
using namespace cad;

// 过几个点的样条轮廓绕轴回转:底部是极点,顶部自动补一个平的圆盘
const nurbs::Curve profile = nurbs::interpolate(
    {{0, 0, 0}, {2, 0, 0.5}, {3, 0, 3}, {1.5, 0, 6}, {2, 0, 8}}, 3);
const brep::Body vase = brep::revolve(profile, {0, 0, 0}, {0, 0, 1});
vase.validate().ok();              // true:2 个面(样条侧面 + 平面顶盖)
vase.massProperties().volume;      // 在曲面上直接积分,不经过网格

// 自由轮廓拉伸;三道截面蒙皮
const brep::Body knob = brep::extrude(closedCurve, {0, 0, 10});
const brep::Body neck = brep::skin({circleA, circleB, circleC}, 2);

// 把若干张曲面缝成实体:重合的边自动共用,留下的平面开口自动封盖
const brep::Body hall = brep::sew({roof, gableFront, gableRear});

// 解析实体的曲面换成等价的 NURBS(体积、面积不变)
const brep::Body asSplines = brep::toSplines(brep::makeTorus(5, 1.5));

brep::writeStep({vase, hall}, "solids.step");
```

| 函数 | 说明 |
|---|---|
| `sew(曲面们, cap = true)` | 把曲面缝成实体。不同曲面的整条边重合时合成一条共用的边,不管两边的参数化、次数、节点是否一样;缩成一点的边(极点)不产生边;一张曲面自己首尾相接时共用一条缝。剩下的开口如果在一个平面里,补一个平面(名为 `"cap"`)。曲面的朝向随意,缝完后统一翻成朝外。缝不成闭合体时抛 `std::invalid_argument`(有边没有对上又封不了、三张以上曲面交于一条边、单侧曲面) |
| `extrude(闭合平面曲线, 向量)` | 一张样条侧面 `"side"` 加两个平面端面 `"bottom"` `"top"`;向量可以是斜的 |
| `revolve(曲线, 轴上一点, 轴向)` | 整圈回转。端点在轴上成为极点,不在轴上补圆盘;闭合曲线得到环(亏格 1) |
| `skin(闭合平面曲线们, 次数)` | 过各截面的蒙皮侧面加首尾两个平面端面 `"start"` `"end"` |
| `toSplines(实体)` | 圆柱、圆锥、球、环面的面换成精确表示它们的有理 NURBS 曲面;平面和边不变 |
| `hasSplines(实体)` | 是否含样条面或样条边 |

做法:样条面永远是**整张曲面**——从第一个节点到最后一个节点,环沿着曲面的四条边走。于是面和边的对应关系只需要"这条边在四条边里的哪一条上",离散时每条边只采样一次、两侧的面共用这些点,网格因此是水密的。体积、面积、质心、惯量是在曲面上按节点区间做高斯求积(发散定理),有理曲面自动细分到两级结果一致;NURBS 圆拉伸出的圆柱体积与 πr²h 相差 1e-13。带样条边的平面(封盖)用格林公式沿边积分。

写出的 STEP 用 FreeCAD 26.3 核对过(手工,不在自动测试里):13 个测试实体和示例的 `freeform_solids.step` 都被读成合法的闭合实体,面的类型和个数一致。体积方面 FreeCAD 自己的 `Volume` 在 B 样条面上偏差可达 1%(圆柱 63.38,而 π·2²·5 = 62.83),所以改用 FreeCAD 的细网格体积对照:16 个实体里与本内核的积分值相差都不超过 1e-4,只有带尖顶的圆锥差 7e-4。反方向,FreeCAD 把方块、球、环面转成 NURBS 后导出的实体能读入,体积与解析值一致;圆柱和圆锥读不了,因为它们的端面成了被圆裁剪的样条平面。

## 图形界面

```sh
./build/cad_gui                     # 打开建模窗口
./build/cad_gui out/parts.step      # 打开并读入文件(.step / .stp / .stl,可以给多个)
./build/cad_gui --selftest          # 不开窗口:把 61 项操作各执行一遍,再检查点选
./build/cad_gui --shot window.png   # 画一个示例并把窗口存成图片
./build/cad_gui --shot w.png --state empty     # ……或空窗口(欢迎卡片)
./build/cad_gui --shot w.png --state palette   # ……或打开的命令搜索
```

`cad_gui` 是原生 C++ 程序(`tools/cad_gui.cpp`):SDL2 开窗口,OpenGL 3.2 画模型,[Dear ImGui](https://github.com/ocornut/imgui) 画面板。Dear ImGui 1.93.1 的源码(MIT 许可)放在 `third_party/imgui/` 里一起编译;SDL2 要事先装好(macOS: `brew install sdl2`,Debian/Ubuntu: `apt install libsdl2-dev`)。找不到 SDL2 或 OpenGL 时 CMake 跳过这个目标,其余照常构建;也可以用 `-DCAD_BUILD_GUI=OFF` 关掉。中文用系统自带的字体显示。

界面是深色主题,模型在渐变背景上逐像素打光(主光、补光、天光和轮廓光),曲面按法向平滑着色,棱保持锐利。

- **工具栏**:最常用的 21 项操作画成图标,按建模顺序分组:创建(长方体、圆柱、球、圆锥、圆环、拉伸、回转)、布尔(合并、减去、相交)、修改(圆角、倒角、抽壳、拔模、偏移)、变换(移动、旋转、复制、删除)、文件(导入、导出),然后是撤销/重做。当前对象不适用的工具变灰;鼠标停在图标上显示中文名、API 名和用法提示。
- **命令搜索**:⌘K(其他系统 Ctrl+K)或点工具栏右端的搜索框,输入中文名、英文 id 或 API 名(`圆角`、`fil`、`makeCylinder`)都能找到全部 61 项操作;↑↓ 选择,回车打开。
- **左栏**:对象列表(眼睛图标控制显示,绿/红圆点表示是否是合法的闭合体,右侧标签区分 B-Rep / NURBS / 网格;双击改名,右键可以隐藏、只显示它、复制、删除),当前实体的**面列表**和**棱列表**(鼠标停在某一行上,视图里对应的面或棱就亮起来),以及**属性卡片**:合法性、拓扑计数、体积、表面积、质心、惯量。
- **中间**:三维视图。左键拖动旋转,右键或 Shift+拖动平移,滚轮朝鼠标所指处缩放;鼠标下将被选中的面或棱预先高亮,单击选中,Shift / ⌘+单击多选。左上角的视图条:适应窗口、轴测/前/右/上、棱、三角形线框、网格;右上角的坐标轴球可以点击,视图平滑地转到那个方向。文档为空时中间是一张"开始建模"卡片。
- **右栏**:上面是打开的工具卡片(作用于哪个对象、参数表单、已选的棱或面、蓝色的"执行"按钮;在输入框里按回车也执行),下面是按组折叠的全部 61 项操作,同时写着中文名和 API 名,可以搜索。需要棱或面的操作用的就是当前选中的棱和面;"选择"组的操作把结果变成选中状态。
- **反馈**:每次操作的结果在视图下方弹出几秒(成功绿色,失败红色并保留更久),也留在底部状态栏;内核拒绝的操作文档不变。状态栏右侧是已选数量、对象数、三角形数。
- **快捷键**(帮助菜单里有完整列表):F 适应窗口,0/1/3/7 轴测/前/右/上,E/W/G 切换棱/线框/网格,Delete 删除当前对象,Esc 先取消选择、再关闭工具,⌘Z / ⌘⇧Z 撤销/重做(40 步)。把 `.step` / `.stl` 文件拖进窗口就是读入。

| 组 | 操作 |
|---|---|
| 基本体 (B-Rep) | 长方体、圆柱、圆锥/圆台、球、圆环、拉伸轮廓、回转轮廓、多面体 |
| 放样与扫掠 | 放样、沿路径扫掠、圆管 |
| 自由曲面实体 | NURBS 曲线拉伸、回转、蒙皮、缝合曲面、解析面换成 NURBS |
| 布尔运算 | 并、差、交(精确 B-Rep) |
| 修改 | 倒角、圆角、整体偏移、偏移面、抽壳、拔模 |
| 变换与管理 | 平移、旋转、复制、改名、面改名、按壳拆分、删除 |
| 选择 | 尖棱、某个面的棱、按名称选面、按朝向选面、与方向平行的面 |
| 网格 (多边形内核) | 转成网格、五种基本体、扭转拉伸、回转、并/差/交、平面切割、缩放、镜像、直线阵列、环形阵列 |
| 距离场 | 输入 `.cad` 模型语言的源码,按给定分辨率生成网格 |
| 文件 | 按路径读 STEP / NURBS 曲面并缝合 / STL,写 STEP / STL / OBJ(路径相对于启动目录) |
| 显示 | 曲面离散精度(每圈段数) |

### 网页版

```sh
./build/cad_web --open            # 启动并在默认浏览器里打开
./build/cad_web --port 9000       # 换端口(默认 8765);不带 --open 时把打印出来的地址贴进浏览器
```

同一个建模器的另一个外壳:`cad_web`(`tools/cad_web.cpp`)是只监听 127.0.0.1 的小服务程序,内核在它里面;界面是一张不依赖任何外部库的网页(`tools/web/index.html`,原生 JS + WebGL)。它不需要 SDL2,在 macOS 和 Linux 上构建。每次启动生成一个随机口令,放在打印出来的地址里,没有口令的请求一律拒绝。

两个界面的文档、操作表和执行逻辑是同一份代码(`tools/gui_core.hpp`),所以操作、参数、默认值、提示信息完全一样,布局也相同。不同的只有:网页版顶栏有"打开 STEP 文件"和下载 STEP / STL / OBJ 的按钮,对象和面可以双击改名;原生版靠拖放和按路径读写,没有 HTTP 和 JSON 这一层,大模型更快。两个程序各有各的文档,互不相通。

### 参数的写法

曲线、曲面、截面、路径这类参数用一行一条的文本写,表单里的默认值就是例子,例如 `interpolate; 0,0,0; 2,0,0.5; 3,0,3`(过这些点的样条)、`circle; 0,0,0; 0,0,1; 5`(圆心、法向、半径)、`arc 10 90 0,0,1`(路径:半径 10 转 90°,绕 z 轴)。

## 目录

```
include/cad/   公共头文件(cad.hpp 为总入口)
src/           polygon solid csg primitives sweep pattern   多边形内核
               sdf sdf_mesh                                 距离场与网格器
               mesh render script io                        网格校验、渲染、模型语言、读写
               brep brep_boolean brep_blend brep_reshape brep_sweep brep_spline
                                                            B-Rep 内核、布尔运算、倒角圆角、偏移/抽壳/拔模、放样/扫掠、NURBS 面的实体
               nurbs nurbs_network nurbs_trim nurbs_offset nurbs_blend nurbs_assembly
                                                            NURBS 曲线和曲面、曲线网格、裁剪/面组/布尔、偏移、过渡与圆角、装配
               step                                         STEP 读写
tools/         cad_cli.cpp:命令行工具 cad;cad_gui.cpp:图形界面(SDL2 + OpenGL + Dear ImGui);
               cad_web.cpp + web/index.html:网页版图形界面;gui_core.hpp:两个界面共用的文档和操作表;
               verify_freecad.py:用 FreeCAD 核对 NURBS 的 STEP 文件
examples/      demo.cpp(多边形内核和 B-Rep 的示例零件)、benz.cpp(用 NURBS 面组搭的奔驰轿车)、freighter.cpp(原创科幻货运飞船)、rocket.cpp(原创运载火箭)、fighter.cpp(原创战斗机)、nist_gearbox.cpp(复原 NIST 测试零件 CTC-02)、step_import.cpp(读入任意 STEP 装配体并展示)、features.cpp(倒角、圆角、拔模、抽壳的零件陈列)、gearmotor.cpp(两级行星减速伺服电机总成)、showcase.hpp(几个示例共用的渲染、切割和动画)、models/*.cad(模型文件)
tests/         自带的轻量测试框架,133 个测试
third_party/   imgui/:Dear ImGui 1.93.1 的源码,只有图形界面用
```

## 已知限制

**距离场**
- 网格是采样出来的近似,误差随格子变小而收敛;锐边会被削掉最多一个格子宽,要锐边就提高 `--res`。薄壁至少要有两三个格子厚。
- `smooth-union` 在两个表面靠近的所有地方都加料,不只是内凹角;外侧鼓出的部分要自己裁掉(见 `bracket.cad`)。它的参数是过渡范围,不是精确的圆角半径。
- 只有等比缩放;没有扭转、弯曲这类会破坏距离性质的变形。
- 模型语言没有循环、条件和自定义函数。

**多边形内核**
- 曲面是分段近似的;体积、面积、惯量是该多面体的精确值,不是理想曲面的值。
- 没有针对多边形实体的倒角、圆角、抽壳(这些在距离场一侧做)、放样和沿路径扫掠。
- BSP 布尔运算适合几千面以内的实体;面数上万或含大量斜面时会明显变慢,结果也可能出现非流形边。稠密网格之间的布尔请在距离场一侧做,切割用 `cut`。
- `triangulate()` 的接缝修复按 1e-6 的绝对容差判断,尺寸远小于此的模型需要先放大。
- `readStl` 按文件原样读入三角形,不检查也不修复开口或朝向错误的网格(可以用 `inspect` 检查)。
- 拉伸轮廓和孔不能自相交,孔必须完全在轮廓内且互不接触。

**B-Rep 与 STEP**
- 布尔运算只处理交线是直线或圆的情形,曲面上的切口还必须沿着绕轴的圆或母线。斜切圆柱(椭圆)、十字相贯的两个圆柱、偏离轴线的球与圆柱、不过轴线的平面切圆锥或环面,都会抛 `std::runtime_error` 说明是哪两个面,而不是给出近似结果。这类零件要先 `tessellate` 再用多边形内核,结果不再是精确曲面。
- 两个实体只沿一条线或一个点接触、切完会留下零厚度的壁时(例如孔恰好与侧壁相切、两个盒子只碰一个角),结果不是合法实体,同样报错拒绝。接触或间隙小于包围盒对角线的 1e-7 的几何按重合处理。
- 布尔结果里共面相邻的面不合并(两个盒子并起来后,齐平的两块顶面仍是两个面);体积和拓扑不受影响,只是面数偏多。
- 带内部空腔的结果(盒子减去完全包在里面的球)是合法的 `Body`,能算质量属性和离散,但还不能写成 STEP。
- 圆角在顶点处只支持"三条互相垂直的凸棱"这一种汇合。只选方块顶面的四条棱(每个顶点两条圆角相交)、非直角的顶点、凹凸混合的顶点都会报错,因为交接处需要本内核没有的曲面。倒角没有这个限制,但凹棱与其他被选的棱在同一顶点相交时可能失败。
- 圆弧棱(不是整圆)不能倒:例如方块先把四条竖棱倒圆后,顶面那一圈由直线和圆弧组成的棱就倒不了。曲面上的直棱(圆柱被平行于轴线的平面切出的棱)、球面和环面上的棱也不能倒。
- 不检查倒角/圆角尺寸是否超出相邻的面:尺寸比旁边的面还宽时,会切进旁边的几何,得到的仍是合法实体但未必是想要的形状。凸棱的两端若外面是空的,切刀会多伸出 4 倍尺寸,附近有别的凸起时可能被碰到。
- 偏移、抽壳、拔模不改变拓扑,所以只在"新曲面仍然交于直线和圆"时可行。做不了的典型情形:只拔模带圆角方块的一面侧壁(斜平面与直立圆柱交于椭圆)、敞开面与相邻面相切(顶棱倒过圆角的方块从顶面抽壳)、壁厚大于某个圆角半径、四个以上的面交于一点且移动后不再共点。这些都会报错,不会给出近似结果。
- 壁厚或拔模角大到让某条边或某个面缩没时会报错;但零件别处自己穿过自己(例如两个相距很近的凸起偏移后相撞)不会被发现,结果可能不是合法形状。
- 扫掠的路径只能由直线段和圆弧相切地接成,不能有折角,也没有螺旋线和样条;截面只有简单多边形(不带孔、不带圆弧)和整圆。截面不会沿路径扭转或缩放。
- 弯曲半径必须大于截面伸向弯心一侧的距离;除此之外不检查扫掠体自己穿过自己(例如路径绕回来撞上前面的一段),那时要么布尔运算报错,要么结果不是合法形状。
- 放样的侧面只有平面和圆锥:圆到多边形(天圆地方)、不同轴或互相倾斜的圆都会报错;多边形截面的顶点数必须相同,对应关系就是给出的顺序,不会自动对齐。扭转的侧面是折成两个三角形的近似,不是直纹面。放样体自相交同样不检查。
- 放样和扫掠只有 C++ 接口,命令行和 `.cad` 模型语言里没有对应的入口。
- 偏移向外时尖角仍是尖角(面沿法向平移),不是严格的等距体;抽壳只能向内。
- 布尔运算里,两个曲面的交线算不出来(不是直线或圆)时,会先在曲面上取 32×32 的网格判断两个面是否真的相交;网格查不出的极小相交可能被漏掉。
- 凹棱的倒角/圆角在端头与相邻面齐平处会留下一小块单独的共面面片(名为 `"fillet end"` / `"chamfer end"`),不影响体积和拓扑。
- 布尔运算、倒角、圆角、偏移、抽壳、拔模只认平面、圆柱、圆锥、球、环面和直线、圆;实体里只要有一个样条面或样条边就抛 `std::invalid_argument`。没有椭圆等其他解析曲线。

**自由曲面实体**
- 样条面必须是整张曲面,没有裁剪曲面:不能在 NURBS 面上挖洞,也不能只取曲面的一部分。别的系统导出的实体里,样条面几乎都是裁剪过的,这样的文件读入时报错说明是哪个面(方块、球、环面这类恰好是整张曲面的可以读)。
- 因为不能做布尔运算,样条实体只能由 `sew`、`extrude`、`revolve`、`skin`、`toSplines` 直接造出来,造出来之后不能再打孔、倒角或抽壳;要继续加工只能 `tessellate` 之后交给多边形内核。
- `sew` 只认整条边对整条边的重合(容差为包围盒对角线的 1e-7):一条边对着另一张曲面的半条边(T 形接头)不会被缝上。封盖只补平面开口。
- 不检查曲面是否自相交或互相穿过:轮廓自交的拉伸、截面扭在一起的蒙皮都能通过拓扑检查,但不是合法形状。`sew` 把每个壳都翻成朝外,所以做不出内部空腔。
- 离散时每个节点区间的格数固定(`segments / 4`),不随曲率调整;一张曲面节点很多时网格会偏密。
- `extrude`、`revolve`、`skin` 的截面必须让开口落在平面里,否则封不了盖而报错;`revolve` 不检查曲线是否穿过轴线。
- 只有 C++ 接口和 STEP 读写;`.cad` 模型语言里没有入口。命令行可以查看、量测、离散含样条面的 STEP 实体。

**NURBS**
- `nurbs::writeStep` 写的是裸的曲线和曲面(几何集),不是实体;要实体用上面的 `brep::sew` 等把曲面缝成 `brep::Body` 再写。
- NURBS 的 STEP 读写用 FreeCAD 26.3(OpenCASCADE)双向核对过,但这是手工核对,不在自动测试里(见上面的 `tools/verify_freecad.py`)。写出方向:示例的 `freeform.step` 和一个含 7 条曲线、8 张曲面的文件,FreeCAD 读入后次数、控制点数、是否有理都一致,逐点求值相差不超过 1e-13。读入方向:FreeCAD 导出的 7 条曲线和 5 张曲面(插值、拟合、圆、椭圆、周期曲线、球、环面、圆柱、放样、点阵曲面),读入后与 FreeCAD 自己的求值相差约 1e-12(文件里的坐标只有 13 位)。
- 读入时周期样条(节点未夹紧)会被换成夹紧的等价曲线,控制点因此与原文件不同、周期性不保留;不支持 `QUASI_UNIFORM`、`BEZIER` 等省略节点的写法。实体文件里面和边下面的 B 样条也会被读出来,但不带裁剪关系。
- 曲面–曲面求交:比第一张曲面上搜索网格的一格还小的闭合小环会被漏掉,只有一两格大的小环可能被抄近路(形状不对、长度偏短),这两种情况加大 `cellsPerSpan` 可以解决——用 120 组随机摆放的球、圆柱、环面、扭曲面片两两求交,互换先后并与更密的搜索对照,119 组一致,不一致的一组就是这样一个两格大的小环;两张曲面相切的地方(包括等径圆柱正交那样交线自交的情形)交线会断开或缺一小段;交线正好穿过某张曲面的极点(球的两极)时,极点两侧可能各缺不到一格;两张曲面沿一条网格线或边界曲线重合、或者有一片贴合时只报错,所以共用一条边的相邻两张面不能直接拿来求交。交线是带参数的点列,点在两张曲面上的误差约为尺寸的 1e-12,`curve()` 是插值曲线而不是精确表示。
- 面组:靠几何重合来缝(默认容差是尺寸的万分之一),不记录拓扑上的公共边和顶点,所以两条边必须在容差内重合才缝得上,差得多的缝隙不会被补;网格在边界附近的疏密由缝合时的边界点决定(每段 8 格),内部才随 `tessellate` 的参数加密;最粗的网格(每段 1 格)里两张鼓面可能塌成同一个多边形;写出的 STEP 里边是过点列的插值样条、不带参数域曲线(pcurve),由读入的系统自己投影;STEP 的读入只认整片样条面的实体(`brep::parseStep`),读不回裁剪过的面组。
- 面组的布尔运算:只处理一般位置——两个面组的面互相穿过。面贴着面(共面、同一个圆柱面)、只是相切、一张面的边界或球的接缝正好落在另一张面上,这些情况求交会报错或者分不出块,需要把其中一个稍微挪开或做大一点;结果里同一张曲面被切开的几块不会再合并成一张面;内外判断用的是对方的网格,离对方表面比网格弦高还近的块可能判错(块的代表点取在块内最宽处,一般离得开);精度跟着面组的容差走(交线的容差取它的四分之一),缝合容差放得很大的面组做出来的结果也粗;每对可能相交的面都完整求一次交,面很多时会慢。例外:两张面在同一个平面上但彼此不接触(比如先后挖出的两个同样深的凹窝的底面),这种情况会被认出来并跳过,不算贴面;判断两张面是否可能相交用的是各自实际用到的那一部分曲面的包围盒,所以一把刀的端面即使落在别的面所在曲面的延伸范围上也不要紧
- 面组的棱边圆角:只做绕一整圈且两侧始终是同两张面的棱;有尖角的棱(方孔的口沿)、两端停在别的面上的棱(轮拱的唇边在车底结束)、三条棱交汇的角都还不行;半径必须小于两侧面的宽度和棱的最小弯曲半径,否则报错;圆角面的节点在轨迹拐弯处仍然很密,带圆角的面组做后续布尔运算和三角化都明显变慢,网格也大(整车的 STL 因为四个轮辋从约 30 MB 涨到约 54 MB)。
- 变换与装配:`symmetric` 要求半边完全在对称面一侧、边界正好落在对称面上(差得多于容差就缝不上,得到开口的面组);布尔运算的“一般位置”限制在对称建模时容易碰到——刀具的接缝或极点正好落在对称面上,把刀具绕自己的轴转一个角度即可;装配只有一层(零件直接摆在总装里,没有子装配),没有约束求解(位置由矩阵直接给);干涉检查受布尔运算限制,面贴着面的两个零件(正好接触)判断不了;体积是各实例之和,互相重叠的部分会算两次;颜色按 AP214 的写法写出,但没有在带界面的软件里核对过显示效果;包围盒取自网格,曲面可能再鼓出一个弦高。
- 过渡面:只有切向连续(G1),没有曲率连续(G2),高光线在接缝处会有折;两条边按参数比例一一对应,边的长度或走向相差很大时过渡面会歪;不能只取边的一段。
- 圆角:只有等半径;圆角面在容差以内与两张曲面相切,不会自动裁剪原曲面(用返回的 `uvA` `uvB` 调 `split` 自己裁);闭合的圆角首尾只是位置相接;球滚到任一张曲面的边界就停,三张面交汇的角点(球面角)没有处理;两张曲面在圆角处夹角接近 180° 时报错;继承了曲面求交的限制(小环、相切、极点)。
- 偏移:结果是容差以内的近似,总是三次非有理曲面,在原曲面只有一阶连续的节点处也只在容差以内相切;只能发现整体翻折(距离大于曲率半径),局部自交不会被裁掉;曲线只能在平面内偏移;有折痕的曲面拟合不到容差会报错。还没有“加厚成实体”(两张等距面加四周的侧壁)。
- 延伸:长度按该端的参数速度折算,直线段是精确的,弯曲处只是近似;自然延伸得太远时曲面会明显甩开,有理曲面的权可能变成非正数而报错;延伸不会自动停在另一张曲面上,要靠之后的求交和裁剪。
- 曲线网格蒙面:结果总是非有理曲面,所以圆弧这样的有理曲线只能近似通过(误差由 `fit` 控制);曲线上的尖角会被重画时抹圆;网格必须是完整的矩形网格(每条截面线与每条引导线都相交),三边面片、五边面片、T 形网格都还不支持;只保证通过曲线,不能指定跨边界的切向或曲率,所以相邻两张蒙面之间只有位置连续。
- 裁剪曲面:边界是参数域里的折线(来自交线的点列,精度就是求交的容差),不是精确的曲线;几条切割线不能互相交叉,也不能正好经过参数域的角点;闭合曲面上跨过接缝的一块会被分成两块(接缝两侧各一块);球的极点在参数域里是一整条边,所以包住极点的一块其外环沿着那条边走。裁剪曲面目前是独立的数据:可以判断点在不在内、算面积、出网格,但还不能作为 `brep::Body` 的面,也不能写进 STEP,带 NURBS 面的实体的布尔运算还没有做。
- 平面截曲面:比搜索网格的一格还小的闭合小环、或者在一格之内来回穿过平面两次的起伏会被漏掉(加大 `cellsPerSpan` 可以找回来);曲面只是与平面相切而不穿过时不给出曲线;截面线自交时(平面过鞍点)给出的是在交叉点相接的两段,而不是两条互相穿过的曲线,交叉点附近一格之内的点会密集到加密的深度上限;曲面有一片贴在平面上时只报错。截面线是带参数的点列,`curve()` 是过这些点的插值曲线,不是精确的交线表示;还没有接到 B-Rep 实体上(不能直接剖切实体得到截面轮廓)。曲线求交把相距不到尺寸 1e-8 的地方算作相交;两个交点靠得比尺寸的千分之一还近时可能只报一个;重合一段的情形只报错,不给出重合区间。
- 节点向量必须是夹紧的;没有周期样条,闭合曲线(如圆)是首尾控制点重合的夹紧曲线,接缝处的光滑性靠控制点位置保证,编辑控制点时不会自动维持。
- 没有降阶。`simplified` 的容差是每去掉一个节点允许的偏差,去掉多个时总偏差可以累加。
- `interpolate` 用弦长参数化,不能指定端点切向;`approximate` 只拟合位置,结果是非有理的。
- `loft` 要求各截面的走向一致(同向、起点对应),不会自动对齐;截面是有理曲线时在齐次坐标里插值,个别情况下会得到非正的权,此时报错。有理曲线的直纹面上,v = 0.5 不一定是两条曲线的正中间(直纹线仍是直线)。
- `closestParameter(s)` 先采样再用牛顿法,曲线每个节点区间取 16 个样本,曲面 8×8;比这更细的起伏可能只找到局部最近点。
- `tessellate` 是均匀参数网格,不按曲率自适应;网格只在曲面的整条边重合或整条边缩成一点时缝合。
- 模型语言里没有 NURBS 的入口;命令行只能查看、取网格和转写 NURBS 的 STEP 文件,不能建模。
- 曲面上的面必须是未裁剪的参数矩形(由绕轴的圆和母线围成)。别的系统导出的零件里,只要有孔开在圆柱面上、或两个曲面相贯,`readStep` 就会报错拒绝,而不是读出错误的形状。平面上的面可以有任意由直线和圆弧围成的边界和孔。
- `readStep` 只取 `MANIFOLD_SOLID_BREP`,忽略装配结构、颜色和单位:长度按文件里的数字原样使用,不做英寸/米到毫米的换算。
- 写出的 STEP 除了自己的往返测试,还用 FreeCAD 26.3 手工核对过示例程序的 5 个实体文件:都读成合法的封闭实体,体积和表面积与本项目算出的一致。核对中发现并修正了一处错误:沿轴线收小的圆锥原先写成负的半顶角,FreeCAD 会把它读成圆柱;现在改为从轴的另一端写,半顶角恒为正。

**图形界面**
- 没有草图和参数化历史:每个操作直接改文档,只能靠撤销回退,文档也不随程序保存(要保留就导出 STEP)。
- 轮廓、曲线、路径靠输入坐标,不能在视图里画;不能用鼠标拖动对象。没有文件选择对话框:读文件靠拖放或输入路径。
- 操作在界面线程里执行,耗时的操作(高分辨率的距离场、大网格的布尔运算)进行时窗口不响应。
- 选中的棱画在最上层,被挡住的也看得见。
- 原生版只在 macOS 上运行过;Linux 的代码路径(Mesa 的 OpenGL 3.2)写了但没有试,Windows 没有考虑。
- 网页版每次操作后把整个场景重新传给页面,上万个三角形以内流畅,更大的网格会变慢;服务程序单线程,只服务本机一个页面。
- `cad_gui --selftest` 检查了每项操作和点选的计算;原生版的面板本身(鼠标点按钮、输入框、拖放、中文输入法)没有自动测试,只核对过程序自己存下的窗口图片。网页版是手工在浏览器里把 61 项操作各跑了一遍。

**整体**
- 不支持 IGES。PNG 不压缩,文件偏大。

## 许可

本项目的代码以 MIT 许可发布,见 [LICENSE](LICENSE)。`third_party/imgui/` 是 Dear ImGui 的源码,版权归其作者,同为 MIT 许可(见该目录下的 `LICENSE.txt`)。
