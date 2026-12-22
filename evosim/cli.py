"""Command-line interface: python -m evosim --N 100 --p0 0.5 ..."""
import argparse

from evosim.core import summarize, wright_fisher


def build_parser():
    parser = argparse.ArgumentParser(
        prog="evosim",
        description="Wright-Fisher simulator of allele frequencies under genetic drift.",
    )
    # CHANGED: --N is no longer required, and --demes is new
    parser.add_argument("--N", type=int,
                        help="population size (number of diploid individuals); not needed with --demes")
    parser.add_argument("--demes", type=str, default=None,
                        help="path to a demes YAML file describing the demography")
    parser.add_argument("--alleles", type=str, default=None,
                        help="path to an alleles YAML file (start time, population, s, mutation); needs --demes")
    parser.add_argument("--p0", type=float, default=0.5,
                        help="initial allele frequency, between 0 and 1 (default 0.5)")
    parser.add_argument("--generations", type=int, default=100,
                        help="maximum number of generations (default 100)")
    parser.add_argument("--replicates", type=int, default=1,
                        help="number of independent replicates (default 1)")
    parser.add_argument("--seed", type=int, default=None,
                        help="random seed; the same seed gives the same results")
    parser.add_argument("--out", type=str, default=None,
                        help="save the plot to this file (e.g. drift.png) instead of showing it")
    parser.add_argument("--no-plot", action="store_true",
                        help="only print the results, do not draw the plot")
    return parser


def main(argv=None):
    # CHANGED: with --demes, run the demography; otherwise --N is needed
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.alleles:
        if not args.demes:
            parser.error("--alleles needs --demes (use examples/constant.yaml for one population)")
        from evosim.alleles import run_alleles_cli
        run_alleles_cli(args)
        return

    if args.demes:
        from evosim.demography import run_demes_cli
        run_demes_cli(args)
        return
    if args.N is None:
        parser.error("give --N (fixed population size) or --demes (a demes file)")

    trajectories = wright_fisher(
        N=args.N,
        p0=args.p0,
        generations=args.generations,
        replicates=args.replicates,
        seed=args.seed,
    )

    results, counts = summarize(trajectories)
    for i, (status, gen) in enumerate(results, start=1):
        if gen is None:
            print(f"Replicate {i}: still segregating after {args.generations} generations "
                  f"(final frequency {trajectories[i - 1, -1]:.3f})")
        else:
            print(f"Replicate {i}: {status} at generation {gen}")
    print(f"Summary: {counts['fixed']} fixed, {counts['lost']} lost, "
          f"{counts['segregating']} segregating")

    if not args.no_plot:
        from evosim.plotting import plot_trajectories
        title = f"N = {args.N}, p0 = {args.p0}, {args.replicates} replicate(s)"
        plot_trajectories(trajectories, title=title, outfile=args.out)
        if args.out:
            print(f"Plot saved to {args.out}")


if __name__ == "__main__":
    main()