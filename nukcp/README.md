# Nu$k$CP baseline

The [authors' supplementary repository](https://github.com/yiyuanwang1988/NukCP) accompanies Chen et al., *NukCP: An Improved Local Search Algorithm for Maximum k-Club Problem* (AAAI 2022). The K-SARA experiments used a modified version of `NukCP.zip`, obtained directly from the NukCP authors. The upstream archive is identified by this SHA-256 digest.

```text
91147f1be61d1e738a2de8bfeb868861430a3de45472d78f89055b6428ac4278
```

The experiment version discarded self-loops and repeated undirected edges, started its wall-clock timer before graph loading, added cooperative stop checks, and validated the reported incumbent. For those settings, obtain the experiment version from its maintainers under the applicable permissions.

Build the experiment version with `make` in its source directory. Run each graph at `k=2,3,4` with `seed=1,2,3`, using a 3,600-second cutoff per seed and no explicit virtual address-space limit.

```sh
./nukcp graph.col 3600 3 1
./nukcp graph.col 3600 3 2
./nukcp graph.col 3600 3 3
```

Report the largest objective across the three seeds. Count it as proved optimal when at least one seed attaining that objective reports `Exact`.
