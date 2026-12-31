# 冻结时间窗的几何参考后端

本目录保存先前严格在线前缀最大值和的几何证明和对应参考代码。新纪录链聚合复用的是已登记端点的静态/稀疏 RMQ、只增标记目录、原生阈值首击查找、双指搜索的摊还，以及时间窗的有限坐标闭包；**并不使用标量后缀和的减法公式**。

- `proofs/temporal_single_log.md`：完整冻结时窗几何和原标量问题的证明。
- `proofs/temporal_rank_free_rmq.md`：不用原键秩的区间最大值查询。
- `proofs/temporal_marked_directory.md`、`temporal_small_rmq.md`、`temporal_finger_directory.md`、`temporal_static_rmq.md`：底层目录与 RMQ。
- `proofs/fast_temporal_independent.md` 等：先前的独立接口审查。
- `temporal_checked/fast_online.py` 与 `temporal_overlay/`：原标量程序与底层模块。其输入/输出不是任意幺半群。

如需核验原标量程序，运行：

```sh
cd temporal_checked
python fast_check.py
```

该程序不实现本目录上一级的新纪录链 source-cell 层及变量坐标推广。上一级的测试用透明扫描模型验证新增层的语义、记录新取不重复和坐标覆盖；复杂度由证明建立。
