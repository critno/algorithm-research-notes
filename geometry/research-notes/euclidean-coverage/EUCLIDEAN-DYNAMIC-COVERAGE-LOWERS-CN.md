# 等半径欧氏盘/球动态覆盖的两个下界

**二维新 gadget（计数）**：固定红点，动态等半径欧氏 disks 覆盖红点数量，ordinary OMv 条件下不能同时 update/query O(N^{1/2−ε})；仅已知寿命的 semi-online 更新亦然。把矩阵行编码进同一弧上的微小径向高差，把列编码进沿弧的横坐标。一个外侧切球只覆盖指定列，而一个中心微移的同半径盘可恰好覆盖行前缀。依次查询相邻前缀未覆盖数之差即可得到 Boolean 矩阵乘的每一行。统一比例放大后全部坐标/半径为 poly整数，严格 gap。这个二维 reduction **依赖计数差**，不是全覆盖布尔下界；与我们 comparable-size L∞ square 离散覆盖的较容易情况不同。先前 Dallant–Iacono ESA2022 square range marking 用小列方框和大行方框，不覆盖等半径欧氏盘。

**三维（全覆盖）**：用 saddle 坐标 (i,j,μ(i²−j²))，向 z 两个相反方向放巨大同半径球，精确隔离行、列。固定红点、动态蓝中心的 directed 或 symmetric exact Hausdorff threshold（等价所有红点被球覆盖）、covered/uncovered count，都有同样的根号下界，且 asymmetric tradeoff update N^{1/2−ε} + query N^{1−ε} 也不可能。整数半径与坐标不靠舍入。semi-online 生命周期也可提前给出。三维还有固定红点集合上最大覆盖重数的 (2−c) witness approximation / 双侧估值因子<√2 条件下界；不适用于全空间 max depth。

**两维/三维连续变半径补充**：若允许两种半径（大球动态，小球围绕矩阵1点永久存在），两个动态并面积/体积结果之差表示未覆盖的小球个数；精确面积/体积比较也有相同条件下界。没有声称连续等半径下界、任意相对近似下界、或 SETH 下界。

证明分别见二维、三维完整稿。普通 OMv/OuMv 条件仍明确保留。