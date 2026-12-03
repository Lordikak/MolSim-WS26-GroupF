# MolSim GroupF

## Members
  - Sasha Marola
  - Campbell Krulewski
  - Jakob Schulz

## Build without VTK
```bash
cmake -S . -B build
cmake --build build -j
```
## Options 

| Option                                  | Effect                                                                                                     |
|-----------------------------------------|------------------------------------------------------------------------------------------------------------|
| -DENABLE_VTK_OUTPUT=ON                  | generate VTK files in `output/VTK`                                                                         |
| -DENABLE_DOXYGEN=OFF                    | dont create the doc_doxygen target                                                                         |
| <a id="LOG_LEVEL"></a> -DLOG_LEVEL=INFO | Set the compile time log level. Options are: `TRACE`, `DEBUG`, `INFO`, `WARN`, `ERROR`, `CRITICAL`, `OFF`. |

run instead with additional option `-DENABLE_VTK_OUTPUT=ON` to generate VTK files in `output/VTK` if running with `vtk` format
```bash
cmake -S . -B build -DENABLE_VTK_OUTPUT=ON
cmake --build build -j
```

### Benchmark build

Disable compile time logging for Benchmarking:
```bash
cmake -S . -B build-bench -DCMAKE_BUILD_TYPE=Release -DLOG_LEVEL=OFF
cmake --build build-bench -j
./build-bench/MolSim input/eingabe-2bodies-lennard-jones.json --dt 0.0002 --end 5 --bench
```

Compile for Benchmaxxing:
```bash
cmake -S . -B build-benchmax -DCMAKE_BUILD_TYPE=Release -DLOG_LEVEL=OFF -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_CXX_FLAGS=-march=native
cmake --build build-benchmax -j
./build-benchmax/MolSim input/eingabe-2bodies-sheet3.json --dt 0.0005 --end 20 --bench
```

## Documentation

Generate the Doxygen documentation into `build/html` (open `build/html/index.html`)
```bash
cmake -S . -B build
cmake --build build --target doc_doxygen
```

## Unit Testing

Run unit tests and capture output into `build/Testing/Temporary/LastTest.log` and `build/Testing/Temporary/LastTestsFailed.log`
```bash
cmake -S . -B build
cmake --build build -j
ctest --test-dir build
```

## Run

```bash
./build/MolSim <input file> [--dt <delta time>] [--start <start time>] [--end <end time>] [--format <formats>]
```

| Option                   | Default  | Effect                                                                                                                                |
|--------------------------|----------|---------------------------------------------------------------------------------------------------------------------------------------|
| `input file`             | -        | Particle input data                                                                                                                   |
| `--dt`                   | 0.014    | Set Time step size per iteration  *Overrides value in file                                                                            |
| `--end`                  | 1000     | Set End time                      *Overrides value in file                                                                            |
| `--start`                | 0        | Set Start time                    *Overrides value in file                                                                            |
| `--format`               | `xyz`    | Formats to write the output as. comma separated. `xyz`, `vtk` (binary), `vtka` (ASCII)                                                |
| `--write_every`          | 10       | Changes how often the output is written                                                                                               |
| `-o`, `--output`         | `output` | Sets the output Directory                                                                                                             |
| `--benchmark`, `--bench` |          | Times the raw simulation time                                                                                                         |
| `--log-level`            | `info`   | Set the log level. Options: `trace`, `debug`, `info`, `warn`, `error`, `off`. Cant go below the Compile time [LOG_LEVEL](#LOG_LEVEL). |

Formats `vtk` and `vtka` are only available when built with `-DENABLE_VTK_OUTPUT=ON`

`./build/MolSim --help` to list options

### Examples:
```bash
./build/MolSim input/eingabe-sonne.txt
./build/MolSim input/eingabe-sonne.txt --dt 0.014 --end 1000 --format vtk,xyz
./build/MolSim input/eingabe-2bodies-lennard-jones.json --dt 0.0002 --end 5
```

## Input file

### JSON Input

Contains a cuboids array; each cuboid defines its origin, particle counts, grid spacing, particle mass, and initial velocity. Multiple cuboids can be specified, each with different values.

Example in `input/eingabe-2bodies-lennard-jones.json`

### YAML Input

Contains cuboid arrays with identical definition to above. Reads boundary behavior specification e.g. Outflow or Reflection.

Example in `input/eingabe-2bodies-sheet3.yaml`

### TXT Input

A list of positions, velocities, and masses

Example in `input/eingabe-sonne.txt`

## Results
results are contained in the folder `output`

## Performance: Direct Sum vs. Linked Cells

Runtime per iteration for a 2D square of Lennard-Jones molecules (`h = 1.1225`, `ε = 5`, `σ = 1`, `r_cutoff = 3.0`, `Δt = 0.0005`, Brownian velocity `0.1`), built with `clang++ -O3 -march=native` (i7-12700K):

| Molecules (Grid) | Direct Sum (1T) | Linked Cells (1T) | Linked Cells (4T) | Speedup (1T) | Speedup (4T) |
|------------------|----------------:|------------------:|------------------:|-------------:|-------------:|
| 1,024 (32×32)    |        443.6 µs |           54.2 µs |           35.1 µs |         8.2× |        12.6× |
| 2,025 (45×45)    |      1,754.0 µs |          107.0 µs |           54.5 µs |        16.4× |        32.2× |
| 3,969 (63×63)    |      6,708.7 µs |          201.1 µs |           87.3 µs |        33.4× |        76.8× |
| 8,100 (90×90)    |     28,985.7 µs |          389.8 µs |          139.5 µs |        74.4× |       207.8× |

![Direct Sum vs. Linked-Cell Benchmark](docs/linked_cells_benchmark.png)

