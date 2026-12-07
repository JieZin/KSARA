# Patched Parsimonious Baseline

This directory contains the patched Parsimonious source used for the baseline
experiments in the accompanying paper. The upstream repository is
`https://github.com/halisalemi/ParsimoniousKClub`; the patch is based on
commit:

```text
92adb86c24cd9265104eadd7f17e898bf121b62c
```

## Patch scope

The patch:

- adds a process-wide monotonic wall-clock deadline that starts before graph
  loading and applies to preprocessing and all optimizer calls;
- passes the remaining time to Gurobi, fixes the solver thread count, and
  removes the original concurrent-method setting;
- preserves valid incumbents and conservative bounds when ICUT is interrupted;
- validates command-line arguments and emitted solutions;
- fixes five degree-array initializations that used `sizeof(int)` for
  `long` elements; and
- adds the CMake and Make build files included here.

It does not change the mathematical formulations, separation logic, branching
logic, or the underlying ICUT algorithm.

## Requirements and build

- Linux
- Gurobi 13.0.2 with a valid license
- A C++17 compiler
- CMake 3.16 or newer, or GNU Make

Set `GUROBI_HOME` to the Gurobi Linux installation directory. For example:

```bash
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DGUROBI_HOME=/path/to/gurobi/linux64
cmake --build build -j
```

Alternatively:

```bash
make GUROBI_HOME=/path/to/gurobi/linux64
```

Both build procedures produce `build/kclub`.

## Input

The paper uses the `dimacs_color` reader:

```text
p edge <number-of-vertices> <number-of-edges>
e <u> <v>
```

Vertices are numbered from 1.

## Reproducing the paper experiments

```bash
./build/kclub \
  --time-limit 3600 \
  --threads 1 \
  ICUT dimacs_color <INSTANCE> <K>
```

Run the command for `K in {2,3,4,5}` on every instance. The positional
arguments select the ICUT method, the DIMACS edge-list reader, the instance
path, and the k-club parameter. The two options set the process-wide wall-clock
cutoff in seconds and the number of Gurobi threads.

The program prints incumbent/bound updates and a final summary. Timeout results
retain the best validated incumbent found before the deadline and are not
reported as a completed proof. Use `./build/kclub --help` for methods and
formats outside the paper experiment.

## License

Copyright (c) 2019 Hosseinali Salemi, Austin L. Buchanan. All rights reserved.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
