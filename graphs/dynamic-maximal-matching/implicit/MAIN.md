# 一般图确定性动态极大匹配：平方根 worst-case 与当前边数三分之一次幂

## 主定理（隐式查询模型）

对固定 n 点简单无向图，任意在线插删边，确定性维护一份真实极大匹配 P。每次更新最坏
  min{ n^{1/2+o(1)}, (m+1)^{1/3+o(1)} polylog n },
其中 m 为当前边数（更新前后相差1无关）。对任意顶点查询实际是否匹配及配偶，polylog n 时间；按需列出全部匹配边 O(n polylog n) 或枚举非孤立点。允许内部查询指针切换，不要求输出每次全部实际匹配边变化；对手可以自适应。空间多项式。若只用固定已知全程边数上界 M，则同样得到 M^{1/3+o(1)} polylog n worst-case。更早 n^(2/3) 与 M^(2/5) 版本被这里的更强固定系统原语替代；原稿独立保留。

已有 CKS 2026 的 n^{1/2+o(1)} 是均摊界（arXiv:2605.00797v1, https://arxiv.org/html/2605.00797v1）。本定理达到同阶最坏单次更新，且密度 M^{1/3} 也为 worst-case。一般图显式逐边 recourse 的 outer handoff 仍未解决。BBKS STOC25 arXiv:2504.20780v2 §7 专门指出两份 maximal matching 的显式转换困难；本定理不冒称解决显式模型。随机 oblivious worst-case polylog 早已有不同结果。

## 1. 更强固定系统原语

给定 CKS k 层 z-subgraph system（Definition 4.1，k≤log n），支持最多 n 次真实在线边更新。令 q=ceil(n/z)。证明文件：
- `FIXED-SYSTEM-CHAINS.md`：逻辑 support matching L 与实际极大匹配 P 的 disjoint increasing-layer reversible repair chains（§1–5）；目标色上的 alternating blocks 与按 blocker counts 的 dyadic scheduler（§6–7）。
- `FIXED-SYSTEM-SCHEDULE.md`（若另附）：准备半相、持久 mate 快照、实际覆盖净变化输出的完整调度细节。

使用接口：
- 预处理 ~O(n(z+q))+n^{1+o(1)}z，包括 CKS 调用的确定性近线性 (z+1)-edge coloring，原始色模板、L/Λ 等既有子图系统列表、实际初次极大匹配、auxiliary free status indexes。
- 全部 ≤n 次编辑中，每次 deterministic worst-case ~O(z+q)。
- 实际 P 可在固定系统内部显式存 mate 数组。每次实际边更新引起的**显式匹配边更改**可能为 ~O(z)，但实际 matched/free **净状态改变点数**仅 polylog n。可直接输出该净状态变化列表，供外部 residual low matcher 使用。
- 逻辑 support L 接近饱和 S：缺点 O(q polylog n)。

为便于独立核对，原语的核心结构如下。逻辑 L 保持 support 匹配，实际 P 可能把其中一些边沿从 L-free A 点出发、层次严格上升的长≤k chain 偷走。每条链根属于逻辑 cared 缺点，链 disjoint；其内部 actual 边受到保护，端点 holes 可通过 neutral actual matching 配对。普通 CKS rematch 中跳过至多 O(kD) 内部顶点和低层 neutral mates（D 为逻辑 S 缺点数），其余照 original R_i 方向偷 intact logical 或 neutral 边，递归层升；实际修复**不改逻辑 L**。逻辑局部编辑只可能溶解少数旧链，恢复剩余 support 边，释放常数真实端点。故不会因重复实际修复使逻辑缺点积累。

每 q 次更新刷新逻辑 L：选原始 surviving 支撑色 T，它对 S 缺点 ≤O(qk)（全部≤n次真实删边只增加≤2n色缺点 incidences）。固定快照 L0∪T，从 L0-uncovered S 出发选非 problematic 交替路径（即不会以 lost covered S 为另一端，CKS §5.4 的路径条件）。准备工作 O(n polylog) 分前半 q 次更新（每步 O(z polylog)），用持久 mate arrays 保证快照准确；期间物理删除记录 dead 标记（同边再插也不返此快照）。将每路径切长度≤z 个目标边的初始 blocks，共 O(D0+n/z)=O(q polylog)。在任意 block 顺序中，逻辑 L 由已选目标记录、未与之冲突的旧 L0 组成，删去 dead 记录；每 block 新增至多两个逻辑边界缺点。其内部大规模显式匹配更新不要求逐个调用 CKS Rematch。只需处理与原有修复链、dead 记录、边界有关的 blockers，维护点计数。轻块 blockers polylog，处理整块长度≤z 扫描并一次同步**实际覆盖净变化** O(polylog)；实际新增 free 端点再调用层升 repair（O(log n) 次实际变化/每点）。

重块用 dyadic scheduler：当前深优先所有 light blocks，剩全 heavy 才 split，孩子进入下一深且本深无新增。总 blocker incidence ≤O(kD+q)，任何单点 block blocker 常数。轻度阈取足够大的 E=Θ(k log n)，则每深首次全 heavy 的块数≤O(kD+q)/E，深度 O(log n)，总 split 数可被吸收到初始 block 数和进度自身，得到总 work slots Õ(q)。后半 q 次更新每步执行足够多 polylog slots，完成后理想非problematic路径把逻辑缺点缩回 O(qk)，真实 dead 记录额外 O(q)，原先修复链没有永久拆坏逻辑 support。于是缺点不会跨相累积。整个准备+执行每update ~O(z+q)，并且每 processed light block 的实际覆盖净变化只有 polylog，split/准备无实际覆盖突增。固定系统每step有 polylog processed block，故全部净 report 仍 polylog。显式 edge recourse 可能 z，密度外层只用 net matched/free 状态，绝不通知每条边被改写的全部端点。

下文采用完整固定系统证明的这一接口。选择 z≈sqrt(n)，q≈sqrt(n)，所有单次费均 n^{1/2+o(1)}。它解决固定场景，尚不承担不同子图系统之间的逐边显式交接。

## 2. 外层一般图：精确后台快照调度

两项 CKS 静态接口：
T4.3 给当前静态 G、z1，~O(n+m) 构造 1 层系统。
T4.4 给 h 层 z_p 系统于 G_p，并提供要删除 E_D 和插入 E_I（真实目标图=(G_p∪E_I)\E_D），对子参数 z_c<z_p 构造 h+1 层系统于 G_c=(G_p∪E_I)\(E_D\E_c)，延期边 E_c⊆E_D 满足 |E_c|≤(z_c/z_p)|E_D|；运行 n^{1+o(1)} z_p+|E_D|+|E_I|（允许原地修改图/长邻接列表）。参数用2幂。T4.4 直接依赖 CKS §6 的 color subset+promotion 与共享旧长列表，不假设深拷贝 m 可廉价。

pad n 到2幂；令 z1=n，每层减半，选底 z_k∈[sqrt(n),2sqrt(n))，k≤log n。令 η 为不超过 n/[100(k+1)z_k] 的最大2幂，故足够大 n 时
  η=Θ(sqrt(n)/log n).
每层周期 P_i=z_i η，P_parent=2 P_child，底 P_k=Θ(n/log n) 并 ≤n/[100(k+1)]。有限小 n 用朴素算法。

每层 i 在真实更新序号 t=j P_i 发起一个**以当时 G(t) 为目标快照**的后台 job，至迟 t+P_i 完成。已完版本存快照时刻 t、支撑系统 S_i、图 G_i、延期 E_i，G_i\E_i=G(t)。各层 job 独立于后续实时图，不等待未完成父 job：
- 根层 fork G(t)，按 T4.3 建，E_1=∅。最坏 O~(n²) 静态工作，除以 P1=nη 得 O~(n/η)=n^{1/2+o(1)} 每真实更新预算。
- 子层发起时取最新已完成父版本，快照年龄≤2P_parent，因为父每 P_parent 发新 job 且按期完。令父快照 s，查真实日志 s..t 和父延期集合 E_p。只需遍历这两者边 ID，在两个图版本中查询，得 E_D=G_p\G(t)、E_I=G(t)\G_p（排除删后重插、插后删除等无净差异）。若 |E_p|≤2(i−2)P_parent，则 |E_D|≤2(i−1)P_parent、|E_I|≤2P_parent。T4.4 给 |E_i|≤2(i−1)P_i。工作 n^{1+o(1)} z_parent+O~(kP_parent)，除以 P_i 得 n^{1+o(1)}/η=n^{1/2+o(1)}；每层专属后台预算，O(log n) 层仅吸收到 o(1)。
- 虚拟持久 RAM：逻辑内存地址映射到持久平衡字典/bit trie。读写 O(polylog n)，每次写 path-copy。父完成版本保留根，子 job fork 后允许逻辑原地写，旧图/长列表保持其原版本可见；任意确定性静态 RAM 算法可暂停/继续，不需复制全部图或 rollback 并行任务。真实图也 fork 持久 adjacency，维护真实 edge log。每job只读取发起时已完成父版本，不产生循环等待。时间戳/边 ID 字长多项式；无限更新序列可用周期计数和有界环日志，保存最近 O(P1) 更新即可。
- 初始空图时所有层 S=∅, U=V，均可先作为时刻0已完成合法系统，底实际匹配空。若初始任意图允许一次 n^{2+o(1)} 预处理，则先 T4.3，再逐层 T4.4（延期空），建底固定系统。上层常有初始版本可用，首个后台周期同样符合年龄界。

**底层 job 产生下一份真正在线服务实例，而非仅图快照。**
在 t 发起。前半 P_k/2 真实更新预算内完成 k 层系统构造及固定系统初始化；工作 n^{3/2+o(1)}（z_parent≈2sqrt n，底 z≈sqrt n），平均 n^{1/2+o(1)}。随后在剩余半周期：先在底实例 replay 延期 E_k 的删除，再按顺序 replay t 之后真实 graph edits；后台每真实更新处理足够大常数×(k+1) 条辅助更新，足以处理 |E_k|+P_k≤(2k−1)P_k，且新每步仅多一真实更新。每条固定系统编辑 worst-case n^{1/2+o(1)}，故赶上开销仍该阶。也可将延期删除提前纳入前半工作，后半只加速真实日志。达到 deadline 时新底实例图等于当下 G，已有真实极大匹配；旧当前服务实例也在同次更新后有效。直接切换公开 mate-query 指针，不进行逐边变换。新实例继续服务至下一底版本上线（≤P_k 个真实更新），总辅助更新数 ≤|E_k|+2P_k≤2k P_k<n，符合固定系统寿命。若任务更早赶上，则逐条实时维护至 deadline。若真实输入停止，未完成后台工作可停止，当前实例依然可查询，不需要未来才能正确。

**最坏界。** 每个真实更新做当前服务 fixed-system update、各层后台时间片、底层追赶。每项预算都 n^{1/2+o(1)}；层数和追赶倍数只 polylog，故 deterministic worst-case n^{1/2+o(1)}。任意时刻答实际 mate，现有底实例显式数组或持久查询，polylog 开销。所有系统末尾只切指针，明确不是显式 recourse bound。

空间及回收：每层至多一个在制及最新完成 job、必要的正在被引用父快照，活跃版本根 O(log n)，持久树共享内存并不要求保存祖先根。每版本逻辑地址数多项式于 n，树开销 polylog；并发活跃空间多项式（通常 n^{2+o(1)} 足够）。删除旧根的持久 DAG 回收按队列分期，不一次递归释放。每次预算与每次最多新分配节点数同阶，若待回收队列非空则净分配不增长；队列空时都为活跃版本空间。底层旧实例销毁同理。此保证不依赖总更新次数。

## 3. 固定最大边数 M：密度 wrapper 参数修改

局部 state machine、残余索引与分支同步的证明参见 `DENSITY-WRAPPER.md`（只保留与后端指数无关的局部结构）和 `RESIDUAL-INDEX.md`。

固定全程 |E|≤M。阈值 t=max(16,ceil(M^{1/3}))。Cold 到原度2t 时开启 Rise 分配高图 slot，每次该顶点 incident 原更新扫16个当前有序邻居，将双方 active 非 Fall 的边逐步纳入 H；新物理边即时 纳入，后激活邻居亦遍历。Rise 完成 Hot。Hot 降到 t 开启 Fall，禁止新增 H 边，每次 incident 原更新删16条仍存高边，空槽后回 Cold。Rise 最多 O(t/16) 次 incident 扫描，Fall 同阶，两态度始终 [t/2,3t]；若长期停留也保持度下界。故所有 nonhot 低度 O(t)，active 计数≤4M/t，高图槽数 h=Θ(M/t) 取2幂。每个原 update 产生 O(1) high edge edits、O(1) 冷热分类和 slot mapping changes；最后所有 Hot-Hot 真实边在 H。全局事件序列确定性，仅依赖原图与状态机，与匹配无关，可供各后台实例重放。

在高 H 的任一底层 fixed-system 上，维护高真实极大匹配 P_H。完整实际 P=P_H∪R，R 在未被 P_H 覆盖的真实顶点之间极大。高极大与 Hot-Hot inclusion 保证任何残余边至少有一 low 端。维护 Hot 的实际 free-low 邻接索引（或 residual oriented free-index），low 自由变化扫 O(t)，Hot free 查索引。一次原更新内部全部 O(1) high micro edits 先完成，累计净实际 P_H coverage changes Δ=polylog h（用 §1 的净状态变化承诺，而非 ~O(z) 条显式边 recourse）；slot mapping 按事件时间翻译，分配/释放发生于孤立未覆盖 slot。按最终图/Hot 分类及旧 free bits 先调整 O(t) 条类别记录，然后统一删与 newly-covered 冲突的 R 边，设置最终高 coverage，自由净变化逐点更新低索引；最后逐个处理 O(|Δ|+1) 新暴露/新边种子，cover-only greedily settle。真实 free Hot-Hot 边不存在：否则两端亦高-free，且边存在 H，矛盾。整个低残余 update O(t polylog n)，不会因为逐条分类邻边重复 repair 而产生 t²。

**不能把完整高外层当黑盒并在换指针时通知全体高点。** 每个底层后台版本携带完整高 P_H 与自己的低 R/索引/slot映射，同步在自己的 replay 时间。高 outer 周期以**原图真实更新**计时，O(1) high edits 每步只常数倍修正延期预算。
在 h 槽高图上选 z_1=h，z_k≈sqrt(h)，η≤h/[100(C0+1)(k+1)z_k] 最大2幂，C0 是每原 update 高编辑常数，P_k=Θ(h/log h)。父年龄≤2P_parent，延期大小≤2C0(i−1)P_i，高辅助更新寿命≤2C0(k+1)P_k<h。每层后台预算 h^{1/2+o(1)}。
底 job 前半周期：
1. 构造 k 层高支撑和固定系统初始高匹配，工作 h^{3/2+o(1)}。
2. **先 replay 完所有高 deferred 删除**，至真正高图快照 H(s)。在这之前不解释旧 slot 对应哪真实顶点（旧 deferred 可能来自早期 slot assignment）。额外 ≤O(h) 次高 fixed-system update，总 h^{3/2+o(1)}。
3. 此时才读同一原图快照 G(s)、分类及映射，扫描 O(M) 边，用现有高 matching coverage 贪心初始化低 R 和 free-low 索引，孤立原标签不枚举，查询缺省 unmatched。
以上在 P_k/2 预算完成，每原 update h^{1/2+o(1)}+(M/h)polylog n。
后半周期加速重放原图事件到实时，每个事件高编辑 O(1)，以及低残余同步 O(t polylog n)。上线时整份 (P_H,R) 同时切换给用户查询，无需向旧 R 通知许多高覆盖改变。此后一直同步实时日志至下一版本退休。在原图每步花费
  h^{1/2+o(1)} + t polylog n + (M/h)polylog n
  = (M/t)^{1/2+o(1)} + t polylog n.
t=M^{1/3} 给 h=Θ(M^{2/3})，故全部 M^{1/3+o(1)} polylog n worst-case。

## 4. 当前 m 而非全程上界，及取两个指数最小

任意初始图的固定M engine 可由实际快照初始化：扫 O(M) 边，将度≥2t 点直接置 Hot，其余 Cold，按真实 Hot-Hot 建高 H，空 slot padding；高层 hierarchy 同时刻从根到叶构造（延期空），建首份高+低有效实例，启动将来所有后台周期。成本 h^{2+o(1)}+M polylog n=M^{4/3+o(1)} polylog n。不是每次操作，仅初始化或改变 M 时的异步工作。

最外层独立错峰 epoch：时刻 t_j 的 m_j，μ_j=m_j+32，令 L_j=max(1,floor(μ_j/16))，下一边界 t_{j+1}=t_j+L_j。发起新 engine 以 M_j=4μ_j 为上界、以 G(t_j) 为固定初始快照；旧已追上 engine 继续服务。新初始化分前半 L_j 时间片，平均 M_j^{4/3+o(1)}/Θ(M_j)=M_j^{1/3+o(1)}；后半每真实更新 replay 常数倍原 graph edits（**重新生成此新阈值状态机事件并执行整个引擎内部后台工作**，不复用旧阈值的高事件），在 deadline 已追上。切换整份 engine 指针。旧引擎从发起至退休跨两相，总更新 L_{j-1}+L_j，因每真实更新 m只±1，μ始终与其发起 μ_{j-1} 常数倍可比、不会超过4μ_{j-1}。因此两个并行预算皆按**当前 m** 而非历史最大。这一代价实际同于此前2/5→1/3更新后的新初始化门槛，等阶恰好可以支付。有限极小 m 用常数规模朴素，初始空图有效。另可用有阈值 guard 的独立 wrapper 构造，结论相同；该周期算法无需复杂 abort 规则。

若还要取 n 与 m 指数最小，在每个 t_j 选择 §2 的 n engine 或 §3 密度 engine 中较优者，近阈值都同阶。当选择 n engine 时 M_j≥n^{3/2}（比较 n^{1/2} 与 M^{1/3}），其 arbitrary snapshot 初始化 n^{2+o(1)} 在 Θ(M_j) epoch 内分摊到 n^{1/2+o(1)} 预算，恰同阶。选择密度时如上。因 m 两相常数倍变化，旧引擎与新预备引擎都不超过当前 min 的同阶 polylog/n^{o(1)} 预算。故最强合并式成立。

## 范围与贡献

核心新增是固定 CKS 系统内的可逆修复链、阻塞 incidences 控制的 dyadic 整块刷新与净覆盖输出（独立完整证明），从而去掉早先隐式 fixed-system 的 (n/z)^2 项。其余后台父快照、延期、残余状态机与尺度重建严格调整参数即可。该组合不需要跨根显式匹配交接。若未来解决一般不同 guard 之间的显式转换，仍可进一步强化模型；当前不要将这里的 pointer switch 写成显式边 recourse。
