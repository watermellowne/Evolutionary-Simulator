import platform
import time

import numpy as np

from evosim import fast


def best_time(func, repeats):
    times = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        func()
        times.append(time.perf_counter() - t0)
    return min(times)


def main():
    backends = fast.available_backends()
    print("Hardware")
    print(f"  CPU:      {platform.processor() or platform.machine()}")
    print(f"  Machine:  {platform.machine()}, {platform.system()} {platform.release()}")
    print(f"  Python:   {platform.python_version()}, NumPy {np.__version__}")
    print(f"  Backends available: {', '.join(backends)}")
    if "avx2" not in backends:
        print("  (AVX2 not available: the C extension is not built or the CPU has no AVX2)")

    # 1. the step itself: 4 alleles x 1,000,000 replicates
    K, R = 4, 1_000_000
    rng = np.random.default_rng(0)
    base = np.ascontiguousarray(rng.dirichlet(np.ones(K), R).T)
    s = np.array([0.02, 0.0, -0.01, 0.0])
    u = np.array([1e-4, 1e-4, 1e-4])
    v = np.array([1e-5, 1e-5, 1e-5])

    print(f"\nMutation + selection step, {K} alleles x {R:,} replicates (best of 10)")
    results, times = {}, {}
    for b in backends:
        P = base.copy()
        fast.step(P, s, u, v, b)
        results[b] = P

        def run(b=b):
            P = base.copy()
            fast.step(P, s, u, v, b)

        times[b] = best_time(run, 10)
        print(f"  {b:7s} {times[b] * 1000:8.2f} ms")
    if "scalar" in times:
        print(f"  speed-up scalar C vs NumPy: {times['numpy'] / times['scalar']:.1f}x")
    if "avx2" in times:
        print(f"  speed-up AVX2 vs scalar C:  {times['scalar'] / times['avx2']:.1f}x")
        print(f"  speed-up AVX2 vs NumPy:     {times['numpy'] / times['avx2']:.1f}x")

    # 2. a whole simulation (sampling included)
    args = dict(N=1000, p0=[0.1, 0.05, 0.85], s=[0.02, -0.01, 0.0], generations=100,
                replicates=20_000, mu_forward=[1e-4, 1e-4], mu_back=[0.0, 0.0], seed=1)
    print(f"\nWhole simulation: {args['replicates']:,} replicates x {args['generations']} generations (best of 3)")
    finals, full = {}, {}
    for b in backends:
        finals[b] = fast.simulate_batch(**args, backend=b)
        full[b] = best_time(lambda b=b: fast.simulate_batch(**args, backend=b), 3)
        print(f"  {b:7s} {full[b]:8.3f} s")
    if "avx2" in full:
        print(f"  speed-up AVX2 vs scalar C:  {full['scalar'] / full['avx2']:.2f}x "
              "(the multinomial sampling, done by NumPy, is the same for every backend)")

    same = all(np.array_equal(results[b], results["numpy"]) for b in backends) and \
        all(np.array_equal(finals[b], finals["numpy"]) for b in backends)
    print(f"\nIdentical results for every backend: {same}")


if __name__ == "__main__":
    main()
