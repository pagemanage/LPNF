#!/usr/bin/env python3
"""
nprng.py - nearest probable primes around big structured numbers.

For each starting number C (an up-arrow number, a power tower, a random number,
or a digit permutation of an earlier prime) it searches C+k upward and C-k
downward at the same time and records the smallest k on each side that gives a
probable prime (base-2 strong test, then confirmed with BPSW).

Designed to idle quietly in a macOS terminal:
  * uses about 25% of the cores (worker processes, not threads: Python's GIL),
  * runs at low priority (nice), small memory, no GPU,
  * redraws a live matrix of progress,
  * stores every prime compactly as "C +/- k" in a gzip'd JSON-lines file,
    so even a 20,000-digit prime costs only a few hundred bytes on disk.

Requires: pip install gmpy2

Examples
  python3 nprng.py run 4^^3 5^^3 2^^5 6^^3        # the four up-arrow centers
  python3 nprng.py run 3^3^9 rand:5000            # power tower, random 5000-digit n
  python3 nprng.py perms --random 10              # largest + 10 random larger
                                                  # permutations of each base prime
  python3 nprng.py pi --digits 20000000           # locate prime tails in pi
  python3 nprng.py show                           # print the results table
  python3 nprng.py export results.csv [--full]    # CSV, optionally with all digits
For an extra-quiet run on macOS (efficiency cores only):
  taskpolicy -b python3 nprng.py run 2^^5
"""
import argparse, gzip, json, math, os, random, re, secrets, sys, time
from multiprocessing import Pool, cpu_count

try:
    import gmpy2
    from gmpy2 import mpz
except ImportError:
    sys.exit("gmpy2 is required:  pip install gmpy2")

HOME = os.path.expanduser("~/.nprng")
RESULTS = os.path.join(HOME, "results.jsonl.gz")
MAX_DIGITS = 200_000          # refuse anything larger (not testable anyway)
sys.set_int_max_str_digits(0) if hasattr(sys, "set_int_max_str_digits") else None


# ---------------------------------------------------------------- centers ---
def tetration(a, b):
    x = mpz(1)
    for _ in range(b):
        if x * math.log10(a) > MAX_DIGITS:
            raise ValueError(f"{a}^^{b} has far more than {MAX_DIGITS:,} digits")
        x = mpz(a) ** int(x)
    return x


def tower(parts):
    """a^b^c^... evaluated right to left."""
    e = mpz(parts[-1])
    for a in reversed(parts[:-1]):
        if e * math.log10(a) > MAX_DIGITS:
            raise ValueError("power tower has too many digits")
        e = mpz(a) ** int(e)
    return e


def parse_center(spec):
    """Return (C, canonical spec). Supported:
    a^^b, a^^^b, a^b^c..., rand:D, perm:<parent>:<seed or max>, or a plain integer."""
    s = spec.replace("↑↑↑", "^^^").replace("↑↑", "^^").replace("↑", "^").strip()
    if m := re.fullmatch(r"(\d+)\^\^\^(\d+)", s):
        a, b = int(m[1]), int(m[2])
        if b == 1:
            return mpz(a), s
        h = a                       # a^^^1 = a;  a^^^b = a^^(a^^^(b-1))
        for _ in range(b - 2):
            if h > 64:
                raise ValueError(f"{s} is far too large")
            h = int(tetration(a, h))
        if h > 64:
            raise ValueError(f"{s} is far too large")
        return tetration(a, h), s
    if m := re.fullmatch(r"(\d+)\^\^(\d+)", s):
        return tetration(int(m[1]), int(m[2])), s
    if re.fullmatch(r"\d+(\^\d+)+", s):
        return tower([int(t) for t in s.split("^")]), s
    if m := re.fullmatch(r"rand:(\d+)", s):
        d = int(m[1])
        n = mpz(10) ** (d - 1) + mpz(secrets.randbelow(9 * 10 ** (d - 1)))
        return n, f"int:{n}" if d <= 40 else _store_random(n, d)
    if m := re.fullmatch(r"perm:(.+):(max|\d+)", s):
        parent = prime_from_record_spec(m[1])
        return permute(parent, m[2]), s
    if m := re.fullmatch(r"int:(\d+)", s):
        return mpz(m[1]), s
    if re.fullmatch(r"\d+", s):
        return mpz(s), f"int:{s}"
    raise ValueError(f"cannot parse center '{spec}'")


def _store_random(n, d):
    """Random centers can't be rebuilt from a formula, so keep their digits in a
    small compressed side file and refer to it by hash."""
    os.makedirs(os.path.join(HOME, "rand"), exist_ok=True)
    tag = f"{d}d_{secrets.token_hex(4)}"
    with gzip.open(os.path.join(HOME, "rand", tag + ".gz"), "wt") as f:
        f.write(str(n))
    return f"randfile:{tag}"


def load_randfile(tag):
    with gzip.open(os.path.join(HOME, "rand", tag + ".gz"), "rt") as f:
        return mpz(f.read())


def center_value(spec):
    if spec.startswith("randfile:"):
        return load_randfile(spec.split(":", 1)[1])
    return parse_center(spec)[0]


def prime_from_record_spec(s):
    """'<center>+k' or '<center>-k' -> the prime."""
    m = re.fullmatch(r"\[(.+)\]([+-])(\d+)", s)
    if not m:
        raise ValueError(f"bad prime spec {s}")
    C = center_value(m[1])
    return C + int(m[3]) if m[2] == "+" else C - int(m[3])


def permute(p, how):
    digits = list(str(p))
    if how == "max":
        return mpz("".join(sorted(digits, reverse=True)))
    rng = random.Random(int(how))
    for _ in range(10_000):
        rng.shuffle(digits)
        if digits[0] != "0":
            q = mpz("".join(digits))
            if q > p:
                return q
    raise ValueError("no larger permutation found (digits already maximal?)")


# ------------------------------------------------------------------ sieve ---
def small_primes(limit):
    sieve = bytearray([1]) * (limit // 2)
    for i in range(1, int(limit ** 0.5) // 2 + 1):
        if sieve[i]:
            p = 2 * i + 1
            sieve[p * p // 2::p] = bytes(len(range(p * p // 2, limit // 2, p)))
    return [2] + [2 * i + 1 for i in range(1, limit // 2) if sieve[i]]


_PRIMES_CACHE = {}


def sieve_bound(digits):
    # deeper sieve pays off for bigger numbers; capped to keep memory small
    return 10 ** 5 if digits < 500 else 2 * 10 ** 6 if digits < 5000 else 10 ** 7


def survivors(C, side, k0, width, bound):
    """Offsets k in [k0, k0+width) with C+side*k free of factors <= bound."""
    if bound not in _PRIMES_CACHE:
        _PRIMES_CACHE[bound] = small_primes(bound)
    alive = bytearray([1]) * width
    for p in _PRIMES_CACHE[bound]:
        r = int(C % p)
        # C + side*k ≡ 0 (mod p)  <=>  k ≡ -side*r (mod p)
        first = (-side * r) % p
        start = (first - k0) % p
        alive[start::p] = bytes(len(range(start, width, p)))
    out = [k0 + i for i in range(width) if alive[i]]
    if C <= 2 * bound + width:        # tiny centers: keep small primes themselves
        ps = set(_PRIMES_CACHE[bound])
        out = sorted(set(out) | {k0 + i for i in range(width) if (C + side * (k0 + i)) in ps})
    return out


# ---------------------------------------------------------------- workers ---
_C = None


def _init(c_str, nice):
    global _C
    try:
        os.nice(nice)
    except OSError:
        pass
    _C = mpz(c_str)


def _test(job):
    side, k = job
    n = _C + side * k
    return side, k, bool(n > 1 and gmpy2.is_strong_prp(n, 2))


# ---------------------------------------------------------------- display ---
class Display:
    def __init__(self, rows):
        self.rows = rows
        self.tty = sys.stdout.isatty()
        self.last = 0

    def draw(self, force=False):
        now = time.time()
        if not force and now - self.last < 1.0:
            return
        self.last = now
        hdr = f"{'#':>3} {'center':<22}{'digits':>8} {'dir':^3} {'status':<8}{'tests':>7}{'k':>9}{'g':>7} {'tested now':<16}"
        w = self.rows[0]["workers"] if self.rows else 0
        saved = sum(r[s]["status"] in ("found", "saved") for r in self.rows for s in (1, -1))
        lines = [f"nprng  {time.strftime('%H:%M:%S')}   workers={w}/{cpu_count()}   cpu≈{100 * w // cpu_count()}%"
                 f"   saved {saved}/{2 * len(self.rows)}", hdr, "-" * len(hdr)]
        for i, r in enumerate(self.rows, 1):
            for side in (+1, -1):
                s = r[side]
                k = s["k"] if s["k"] is not None else s["scan"]
                g = f"{s['k'] / r['lnC']:.3f}" if s["k"] is not None else ""
                lines.append(f"{i:>3} {r['label'][:22]:<22}{r['digits']:>8} {'+' if side > 0 else '-':^3} "
                             f"{s['status']:<8}{s['tests']:>7}{k:>9}{g:>7} {s['now']:<16}")
        text = "\n".join(lines)
        if self.tty:
            sys.stdout.write("\x1b[H\x1b[J" + text + "\n")
        else:
            sys.stdout.write(lines[-1] + "\n" if not force else text + "\n")
        sys.stdout.flush()


# ----------------------------------------------------------------- search ---
def done_specs():
    out = set()
    if os.path.exists(RESULTS):
        for rec in read_results():
            out.add((rec["center"], rec["dir"]))
    return out


def read_results():
    with gzip.open(RESULTS, "rt") as f:
        for line in f:
            if line.strip():
                yield json.loads(line)


def append_result(rec):
    os.makedirs(HOME, exist_ok=True)
    with gzip.open(RESULTS, "at") as f:   # each append is its own gzip member
        f.write(json.dumps(rec, separators=(",", ":")) + "\n")


def search(specs, workers, nice, klass=None):
    centers = []
    for spec in specs:
        C, canon = parse_center(spec) if not spec.startswith("randfile:") else (center_value(spec), spec)
        d = len(str(C))
        centers.append((canon, C, d, klass.get(spec) if klass else None))
    rows = []
    for canon, C, d, _ in centers:
        r = {"label": canon if len(canon) < 23 else canon[:10] + "…" + canon[-11:], "digits": d,
             "lnC": float(gmpy2.log(C)), "workers": workers}
        for side in (+1, -1):
            r[side] = {"status": "queued", "tests": 0, "k": None, "scan": 0, "now": ""}
        rows.append(r)
    disp = Display(rows)
    already = done_specs()

    for (canon, C, d, kl), r in zip(centers, rows):
        sides = [s for s in (+1, -1) if (canon, "+" if s > 0 else "-") not in already]
        for s in (+1, -1):
            if s not in sides:
                r[s]["status"] = "saved"
        if not sides:
            continue
        bound = sieve_bound(d)
        width = max(2000, int(6 * r["lnC"]))       # window per side per pass
        t0 = time.time()
        with Pool(workers, initializer=_init, initargs=(str(C), nice)) as pool:
            k0 = 0
            while sides:
                for s in sides:
                    r[s]["status"] = "sieving"
                disp.draw(True)
                cand = {s: survivors(C, s, k0, width, bound) for s in sides}
                for s in sides:
                    r[s]["status"] = "testing"
                # interleave both directions by increasing k; batches keep order exact
                jobs = sorted(((s, k) for s in sides for k in cand[s]), key=lambda j: (j[1], -j[0]))
                batch = max(2, workers * 2)
                for i in range(0, len(jobs), batch):
                    chunk = [j for j in jobs[i:i + batch] if j[0] in sides]
                    if not chunk:
                        continue
                    hits = {}
                    for s, k, ok in pool.imap(_test, chunk):
                        r[s]["tests"] += 1
                        r[s]["scan"] = k
                        r[s]["now"] = "…" + str(C + s * k)[-12:]
                        if ok and (s not in hits or k < hits[s]):
                            hits[s] = k
                        disp.draw()
                    for s, k in hits.items():
                        P = C + s * k
                        if not gmpy2.is_bpsw_prp(P):     # base-2 pseudoprime: extremely rare
                            continue
                        r[s].update(status="found", k=k, now="…" + str(P)[-12:])
                        append_result({"center": canon, "dir": "+" if s > 0 else "-", "k": k,
                                       "digits": len(str(P)), "g": round(k / r["lnC"], 5),
                                       "bpsw": True, "class": kl, "tests": r[s]["tests"],
                                       "secs": round(time.time() - t0, 1),
                                       "tail12": str(P)[-12:], "when": time.strftime("%Y-%m-%d %H:%M:%S")})
                        sides.remove(s)
                    disp.draw(True)
                k0 += width
    disp.draw(True)


# --------------------------------------------------------- permutations ---
def base_primes():
    """The original (non-permutation) primes found so far, in file order."""
    return [rec for rec in read_results() if not rec["center"].startswith("perm:")]


def cmd_perms(args):
    bases = base_primes()
    if args.only:
        bases = [b for b in bases if b["center"] in args.only]
    specs, klass = [], {}
    for n, b in enumerate(bases, 1):
        pspec = f"[{b['center']}]{b['dir']}{b['k']}"
        for how in ["max"] + [str(args.seed + i) for i in range(args.random)]:
            s = f"perm:{pspec}:{how}"
            specs.append(s)
            klass[s] = f"class{n}:{pspec}"
    print(f"{len(specs)} permutation centers from {len(bases)} base primes")
    search(specs, args.workers, args.nice, klass)


# -------------------------------------------------------------------- pi ---
def pi_digits(n):
    path = os.path.join(HOME, f"pi_{n}.txt.gz")
    if os.path.exists(path):
        with gzip.open(path, "rt") as f:
            return f.read()
    print(f"computing {n:,} digits of pi (one time, cached in {path}) ...")
    gmpy2.get_context().precision = int(n * 3.3220) + 64
    s = str(gmpy2.floor(gmpy2.const_pi() * mpz(10) ** n))[1:]   # digits after "3."
    os.makedirs(HOME, exist_ok=True)
    with gzip.open(path, "wt") as f:
        f.write(s)
    return s


def cmd_pi(args):
    s = pi_digits(args.digits)
    print(f"{'prime':<34}{'tail in pi':>16}{'len':>5}{'position':>14}")
    for rec in read_results():
        P = prime_from_record_spec(f"[{rec['center']}]{rec['dir']}{rec['k']}")
        t, best = str(P), None
        for L in range(1, 16):
            pos = s.find(t[-L:])
            if pos < 0:
                break
            best = (t[-L:], L, pos + 1)          # position counted after "3."
        name = f"[{rec['center']}]{rec['dir']}{rec['k']}"
        if best:
            print(f"{name[:34]:<34}{best[0]:>16}{best[1]:>5}{best[2]:>14,}")


# ------------------------------------------------------------ show/export ---
def cmd_show(args):
    if not os.path.exists(RESULTS):
        sys.exit("no results yet")
    print(f"{'center':<40}{'dir':^4}{'k':>9}{'g':>9}{'digits':>8} {'class':<24}")
    for r in read_results():
        print(f"{r['center'][:40]:<40}{r['dir']:^4}{r['k']:>9}{r['g']:>9}{r['digits']:>8} {str(r['class'] or '')[:24]:<24}")


def cmd_export(args):
    import csv
    with open(args.file, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["center", "dir", "k", "g", "digits", "class", "tail12", "tests", "secs"] + (["prime"] if args.full else []))
        for r in read_results():
            row = [r["center"], r["dir"], r["k"], r["g"], r["digits"], r["class"], r["tail12"], r["tests"], r["secs"]]
            if args.full:
                row.append(str(prime_from_record_spec(f"[{r['center']}]{r['dir']}{r['k']}")))
            w.writerow(row)
    print("wrote", args.file)


def main():
    default_workers = max(1, cpu_count() // 4)      # ~25% of the machine
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=default_workers, help=f"worker processes (default {default_workers} = 25%% of cores)")
    ap.add_argument("--nice", type=int, default=15, help="process priority, 0-20, higher = quieter (default 15)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("run", help="search around the given centers")
    p.add_argument("centers", nargs="+")
    p = sub.add_parser("perms", help="largest + N random larger digit permutations of the base primes")
    p.add_argument("--random", type=int, default=10)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--only", nargs="*", help="restrict to these base centers, e.g. 4^^3 5^^3")
    p = sub.add_parser("pi", help="find the longest tail of each prime in the digits of pi")
    p.add_argument("--digits", type=int, default=20_000_000)
    sub.add_parser("show", help="print the results table")
    p = sub.add_parser("export", help="write results to CSV")
    p.add_argument("file")
    p.add_argument("--full", action="store_true", help="include every digit of each prime")
    args = ap.parse_args()
    try:
        os.nice(args.nice)
    except OSError:
        pass
    if args.cmd == "run":
        search(args.centers, args.workers, args.nice)
    elif args.cmd == "perms":
        cmd_perms(args)
    elif args.cmd == "pi":
        cmd_pi(args)
    elif args.cmd == "show":
        cmd_show(args)
    elif args.cmd == "export":
        cmd_export(args)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\nstopped; finished results are saved in", RESULTS)
