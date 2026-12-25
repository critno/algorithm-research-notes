# Directed Single-Source Bottleneck Paths in Double-Logarithmic Time per Edge

[Read the 44-page English manuscript](main.pdf) · [LaTeX entry point](main.tex)

The manuscript organizes the graph algorithm, priority-chain accounting, reverse recovery, the short-seed clock sample, and the full weighted-sequence implementation into one exposition. It gives the research bound of expected O(n+m log log(n+2)) time and linear space, using O(log log(n+2)) random bits. The sharper form after merging parallel arcs is stated in the paper. The complete accelerated implementation has not yet been independently benchmarked; the earlier proof notes remain available in this directory's parent.

Author: Xiangle Chen, Tsinghua University. Research and manuscript preparation used ChatGPT and Claude Opus, as disclosed in the manuscript. Source and PDF are provided together.

Rebuild with `tectonic main.tex` or an ordinary LaTeX toolchain supporting the packages listed in `main.tex`.