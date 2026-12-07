# K-SARA

K-SARA solves the maximum k-club problem on undirected graphs. The
`rebuttal-standard` branch is the solver used for the standard rebuttal runs.
It includes the lower-bound cache limit and incumbent fallback for odd
`k >= 5`, plus a configurable SALB starting-edge limit.

## Build

Use Linux, CMake 3.16 or newer, and a C++11 compiler. Build from the repository
root.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
```

## Run

Pass a DIMACS edge-list file with a `p edge <vertices> <edges>` header and
`e <u> <v>` records using one-based vertex IDs. For example, solve a single
3-club instance with a 3600-second cutoff.

```bash
./build/kClub --graph /path/to/graph.col --k 3 --time 3600 \
  --dir results --lb new --reduction hmrm --mode exact
```

## License

The original K-SARA code is available under the [MIT License](LICENSE).

## Third-party code

- [kPlexS (Maximum-kPlex)](https://github.com/LijunChang/Maximum-kPlex)
  provides the implementations in `code/LinearHeap.h` and `code/Timer.h`
  and portions of `code/Utility.h`. The project also contains shared graph
  and command-line code patterns. See [the kPlexS MIT notice](LICENSES/kPlexS-MIT.txt).
- [popl](https://github.com/badaix/popl) provides the command-line parser in
  `code/popl.hpp`. See [the popl MIT notice](LICENSES/popl-MIT.txt).
