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
| 造曲面 | `bezierPatch` `bilinear` `extrude(曲线, 向量)` `revolve(曲线, 轴上一点, 轴向, 角度)` `ruled(曲线, 曲线)` `loft(曲线组, 次数)` `interpolate(点阵)` `sphere` `cylinder` `torus` `fromSurface(解析曲面, u0, u1, v0, v1)` `fromFace(实体, 面)` |
| 曲面求值 | `at` `evaluate`(点和一、二阶偏导,由此得法向、高斯曲率、平均曲率)`normal` `area` `closestParameters` `isoU` `isoV`(等参线) |
| 求交 | `intersect(曲线, 曲线)`、`intersect(曲线, 曲面)`、`intersectPlane(曲线, 平面上一点, 法向)`;返回参数和交点,沿(第一条)曲线排序。两个形状重合一段时抛 `std::runtime_error` |
| 截面线 | `intersectPlane(曲面, 平面上一点, 法向, 选项)` 返回若干条 `Section`:按顺序排列的点 `points`、每个点在曲面上的参数 `uv`、是否闭合 `closed`,以及 `length()` 和 `curve(次数)`。选项 `SectionOptions{tolerance, cellsPerSpan}`:相邻两点的连线偏离真实截面线不超过 `tolerance`(默认是曲面尺寸的百万分之一);搜索时每个节点区间分成 `cellsPerSpan` 格(默认 16) |
| 未夹紧的节点 | `fromUnclamped(次数, 控制点, 节点, 权)`(曲线和曲面各一个):接受任意不减的节点向量,例如别的系统给出的周期样条,返回参数范围相同、节点夹紧的同一条曲线 |
| STEP | `nurbs::stepText` `writeStep` `parseStep` `readStep`,操作对象是 `nurbs::Geometry{curves, surfaces}`;读入时取出文件里所有的 B 样条曲线和曲面(包括别的系统导出的实体里面和边下面的那些,不含裁剪关系) |
| 曲面操作 | `withKnotU/V` `elevatedU/V` `transposed`(交换 u、v,法向反过来)`transformed` `tessellate(每段 u 格数, 每段 v 格数)` |
| 曲面的切分 | `splitU(u)` `splitV(v)`(切成两半,各自保留原来的参数)`patch(u0, u1, v0, v1)`(取中间一块)`bezierPatches()`(按节点拆成 Bezier 片,共 `spansU() × spansV()` 片,v 方向先变) |
| 曲面的节点与参数 | `refinedU/V(节点表)` `withoutKnotU/V(节点, 次数, 容差)`(只有每一排控制点都用不着这个节点才能去掉)`simplified(容差)` `reversedU/V()`(一个方向倒过来,法向反过来)`reparametrised(u0, u1, v0, v1)` |

所有算法都在齐次坐标 (wx, wy, wz, w) 上进行:有理曲线在那里就是普通的 B 样条,节点插入、升阶、插值和张量积的规则原样适用。升阶是在升阶后的样条空间里按 Greville 点做一次配点求解——原曲线本来就在那个空间里,所以结果是精确的(到舍入误差)。长度和面积用每个节点区间上的 16 点高斯求积,并把区间对半(曲面是四等分)细分到两级结果一致为止;只用一遍的话,单段高次曲线(例如 FreeCAD 把椭圆转成的 14 次多项式曲线)的长度只有三四位有效数字。

求交用的是细分:控制点的包围盒不相交的两段一定不相交(凸包性质),相交的就把较大的一段对半分,直到两段都足够小,再用牛顿法(相切处用带阻尼的最小二乘)收敛到交点,最后去重。所以它不需要初值,也不会漏掉包围盒能分辨的交点。

平面截曲面的做法不同:点到平面的有向距离是 (u, v) 的一个函数,截面线就是它的零线。先在参数域的网格上求这个函数的值(每个节点区间 16 格),哪条网格边两端异号,就在这条边上用带保护的割线法把零点求到 1e-12;每个格子里把零点两两连起来(四条边都有零点时看格子中心的符号决定怎么连),顺着连成折线。然后在相邻两点之间不断插入中点(用牛顿法落回截面线上),直到弦与曲线的偏差小于容差。最后把在空间里首尾重合的折线接起来——截面线跨过回转面的接缝、或者穿过球的极点时,在参数域里是断开的。这样每个点都精确地既在曲面上又在平面上,拓扑(几条、是否闭合)由网格决定,精度由后面的加密决定。球被过极点、过接缝的平面截,圆柱被含接缝母线的平面截,环面被各个方向的平面截,马鞍面被过鞍点的平面截,都在测试里。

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
```

`cad_gui` 是原生 C++ 程序(`tools/cad_gui.cpp`):SDL2 开窗口,OpenGL 3.2 画模型,[Dear ImGui](https://github.com/ocornut/imgui) 画面板。Dear ImGui 1.93.1 的源码(MIT 许可)放在 `third_party/imgui/` 里一起编译;SDL2 要事先装好(macOS: `brew install sdl2`,Debian/Ubuntu: `apt install libsdl2-dev`)。找不到 SDL2 或 OpenGL 时 CMake 跳过这个目标,其余照常构建;也可以用 `-DCAD_BUILD_GUI=OFF` 关掉。中文用系统自带的字体显示。

- **左栏**:对象列表(精确 B-Rep 实体或三角网格;单击设为当前对象,勾选框控制显示,圆点表示是否是合法的闭合体)、当前实体的**面列表**(编号、名称、曲面类型)和**棱列表**(编号、曲线类型、尖棱/光滑),下面是 `validate` 的检查结果和 `massProperties` 的体积、表面积、质心、惯量。
- **中间**:三维视图。左键拖动旋转,右键或 Shift+拖动平移,滚轮缩放,F 适应窗口;单击选面或棱,Shift+单击多选,Esc 取消。选中的面和棱在列表和视图里同时高亮。
- **右栏**:全部 61 项操作,按组折叠,每项同时写着中文名和对应的 API 名(如"圆角 `brep::fillet`"),可以按任一种名字搜索。表单由程序里的一张操作表生成,默认值大多能直接执行。需要棱或面的操作(倒角、圆角、偏移面、抽壳、拔模、面改名)用的就是当前选中的棱和面;"选择"组里的 `sharpEdges`、`edgesOfFace`、`facesNamed`、`facesFacing`、`facesAlong` 把结果变成选中状态。
- **菜单**:编辑(撤销/重做 40 步,Ctrl+Z / Ctrl+Shift+Z,macOS 上是 ⌘)、视图(轴测/前/上/右、显示棱、网格与坐标轴、三角形线框)。把 `.step` / `.stl` 文件拖进窗口就是读入;写文件用"文件"组里的操作。
- **底部**:上一次操作的结果;内核拒绝的操作(比如对带 NURBS 面的实体做布尔运算)把原因用红字显示在这里,文档不变。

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
               nurbs                                        NURBS 曲线和曲面
               step                                         STEP 读写
tools/         cad_cli.cpp:命令行工具 cad;cad_gui.cpp:图形界面(SDL2 + OpenGL + Dear ImGui);
               cad_web.cpp + web/index.html:网页版图形界面;gui_core.hpp:两个界面共用的文档和操作表;
               verify_freecad.py:用 FreeCAD 核对 NURBS 的 STEP 文件
examples/      demo.cpp(多边形内核和 B-Rep 的示例零件)、models/*.cad(模型文件)
tests/         自带的轻量测试框架,115 个测试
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
- 没有一般的曲面–曲面求交(只有平面截曲面),没有等距(偏移)曲线和曲面。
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
