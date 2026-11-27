# nprng

Find the nearest probable primes above and below very large structured numbers, such as up-arrow numbers (2↑↑5 = 2^65536, 19,729 digits), power towers, random numbers, or digit permutations of earlier primes.

For a starting number C, nprng searches C + k upward and C − k downward at the same time. It records the smallest k on each side as **P = C ± k**, together with the normalized gap g = k / ln C.

It is made to idle quietly in a macOS terminal (tuned for an Apple M4 Max), but it runs anywhere Python 3.9+ and gmpy2 do.

## Setup

```sh
bash setup.sh
```

This creates a `.venv` with gmpy2 and a `./nprng` launcher. If no prebuilt gmpy2 fits your Python, it builds one through Homebrew.

## Usage

```sh
./nprng run 4^^3 5^^3 2^^5 6^^3     # the four testable up-arrow numbers
./nprng run 3^3^9 rand:5000         # a power tower, a random 5,000-digit number
./nprng perms                       # largest + 10 random larger permutations of each prime
./nprng pi                          # where each prime's final digits appear in π
./nprng show                        # results table
./nprng export results.csv --full   # CSV with every digit
```

A live table shows each center and direction with its tests, k, g and the digits being tested.

## Resource use

- Uses about 25% of the cores by default (`--workers N` to change), as separate processes.
- Runs at low priority (`--nice 15`). Memory use is small, and the GPU is not used.
- `taskpolicy -b ./nprng run 2^^5` keeps it on the efficiency cores on macOS.

## Results

Each prime is saved the moment it is found, to `~/.nprng/results.jsonl.gz`. It is stored as C ± k, so even a 20,000-digit prime takes only a few hundred bytes. Ctrl-C is safe: a rerun skips results already saved.

Results are probable primes (base-2 strong test, confirmed with BPSW), not proven primes.

## More

See the [wiki](../../wiki) for the full command reference, center syntax, method and results so far.

## Licence
Released under the MIT License; see LICENSE. You may use, modify and redistribute the code, including in closed-source work, provided the copyright notice is kept.
