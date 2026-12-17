#!/usr/bin/env -S uv run
# /// script
# dependencies = [
#   "pandas",
#   "altair",
#   "vl-convert-python",
# ]
# ///

import argparse
import os
import sys

import altair as alt
import numpy as np
import pandas as pd


def weighted_median(lengths, counts):
    order = np.argsort(lengths.to_numpy())
    lengths = lengths.to_numpy()[order]
    cum = counts.to_numpy()[order].cumsum()
    n = cum[-1]
    lo = lengths[np.searchsorted(cum, (n + 1) // 2)]
    hi = lengths[np.searchsorted(cum, n // 2 + 1)]
    return (lo + hi) / 2


def format_bp(x):
    return f"{x:,.0f}" if float(x).is_integer() else f"{x:,.1f}"


def main():
    parser = argparse.ArgumentParser(
        description="Plot read length distributions from Skope len output"
    )
    parser.add_argument("input_files", nargs="+", help="Input TSV file(s) from 'skope len'")
    parser.add_argument("-o", "--output", help="Output PNG filename (default: <input_prefix>-lenhist.png)")
    parser.add_argument("-f", "--force", action="store_true", help="Overwrite existing output files")
    parser.add_argument("-d", "--debug", action="store_true", help="Enable debug output")
    parser.add_argument("-t", "--title", default="Read length distribution",
                        help="Plot title (default: %(default)s)")
    parser.add_argument("--log-scale", action="store_true",
                        help="Use log scale for y-axis")
    parser.add_argument("--max-len", type=int, default=None,
                        help="Maximum x-axis limit")
    parser.add_argument("--min-len", type=int, default=0,
                        help="Minimum x-axis limit (default: 0)")
    parser.add_argument("--min-y", type=float, default=None,
                        help="Minimum y-axis limit")
    parser.add_argument("--max-y", type=float, default=None,
                        help="Maximum y-axis limit")
    parser.add_argument("--facet", action="store_true",
                        help="Facet by sample instead of overlaying")
    parser.add_argument("-m", "--mode", choices=["hist", "kde"], default="hist",
                        help="Plot mode: hist (histogram, default) or kde (kernel density estimation)")
    parser.add_argument("-b", "--bin-step", type=int, default=100,
                        help="Bin step size in bp for hist mode (default: 100)")
    parser.add_argument("--bandwidth", type=float, default=100.0,
                        help="Bandwidth for KDE smoothing in kde mode (default: 100.0)")
    parser.add_argument("-c", "--colours", "--colors", default="category20",
                        help="Altair/Vega-Lite color scheme (default: %(default)s)")

    args = parser.parse_args()

    input_filename = os.path.basename(args.input_files[0])
    input_prefix = os.path.splitext(input_filename)[0]

    if args.output is None:
        args.output = f"{input_prefix}-lenhist.png"

    if os.path.exists(args.output) and not args.force:
        print(f"ERROR: Output file already exists: {args.output}")
        print("Use --force to overwrite existing files")
        sys.exit(1)

    try:
        dfs = []
        for input_file in args.input_files:
            if not os.path.exists(input_file):
                print(f"ERROR: File {input_file} does not exist")
                sys.exit(1)

            if os.path.getsize(input_file) == 0:
                print(f"ERROR: File {input_file} is empty")
                sys.exit(1)

            file_df = pd.read_csv(input_file, sep='\t')

            if args.debug:
                print(f"\n{input_file}:")
                print(f"  Columns: {list(file_df.columns)}")
                print(f"  Shape: {file_df.shape}")
                print("  First few rows:")
                print(file_df.head())

            dfs.append(file_df)

        df = pd.concat(dfs, ignore_index=True)

        if df.empty:
            print("ERROR: Input files have no data")
            sys.exit(1)

        required_cols = {"sample", "length", "count"}
        missing = [c for c in required_cols if c not in df.columns]
        if missing:
            print(f"ERROR: Data missing required columns: {', '.join(missing)}")
            sys.exit(1)

        if args.debug:
            print(f"\nData summary:")
            print(f"  Shape: {df.shape}")
            print(f"  Total reads: {df['count'].sum()}")
            print(f"  Length range: {df['length'].min()} to {df['length'].max()}")
            print(f"  Samples: {df['sample'].unique().tolist()}")

        sample_order = df["sample"].dropna().astype(str).unique().tolist()

        # Exact per-sample median over the plotted length range
        in_range = df[df["length"] >= args.min_len]
        if args.max_len is not None:
            in_range = in_range[in_range["length"] <= args.max_len]
        medians = (
            in_range.groupby("sample")[["length", "count"]]
            .apply(lambda g: weighted_median(g["length"], g["count"]))
            .rename("median")
            .reset_index()
        )
        labels = {
            row.sample: f"{row.sample} (median {format_bp(row.median)} bp)"
            for row in medians.itertuples()
        }
        medians["label"] = medians["sample"].map(labels)
        label_order = [labels[s] for s in sample_order if s in labels]
        if args.debug:
            print(f"\nMedians:\n{medians}")

        alt.data_transformers.enable("json")

        y_scale_kwargs = {"type": "log" if args.log_scale else "linear"}
        if args.min_y is not None or args.max_y is not None:
            y_scale_kwargs["domain"] = [
                args.min_y if args.min_y is not None else 0,
                args.max_y,
            ]
        y_scale = alt.Scale(**y_scale_kwargs)
        color = alt.Color(
            "label:N",
            title="Sample",
            sort=label_order,
            scale=alt.Scale(scheme=args.colours),
        )

        if args.mode == "kde":
            # Filter data by x limits before expanding
            kde_source = df.copy()
            kde_source = kde_source[kde_source["length"] >= args.min_len]
            if args.max_len is not None:
                kde_source = kde_source[kde_source["length"] <= args.max_len]

            # Expand data for KDE: repeat each length by its count
            expanded_rows = []
            for _, row in kde_source.iterrows():
                for _ in range(int(row["count"])):
                    expanded_rows.append({
                        "sample": row["sample"],
                        "length": row["length"]
                    })
            kde_df = pd.DataFrame(expanded_rows)
            kde_df["total_count"] = kde_df.groupby(["sample"])["length"].transform("count")
            kde_df["label"] = kde_df["sample"].map(labels)
            data = pd.concat([kde_df, medians], ignore_index=True)

            x_scale_kwargs = {"zero": False}
            if args.max_len is not None:
                x_scale_kwargs["domain"] = [args.min_len, args.max_len]

            x_scale = alt.Scale(**x_scale_kwargs)
            line = (
                alt.Chart()
                .transform_filter("!isValid(datum.median)")
                .transform_density(
                    density="length",
                    groupby=["sample", "label", "total_count"],
                    bandwidth=args.bandwidth,
                    as_=["length", "density"],
                )
                .transform_calculate(frequency="datum.density * datum.total_count")
                .mark_line(strokeWidth=2, interpolate="monotone", clip=True)
                .encode(
                    x=alt.X("length:Q", title="Read length (bp)", scale=x_scale),
                    y=alt.Y("frequency:Q", title="Frequency", scale=y_scale),
                    color=color,
                )
            )
        else:
            min_len = args.min_len
            max_len = args.max_len if args.max_len else int(df["length"].max())

            # aggregate in pandas land
            binned = df.copy()
            binned["bin"] = (binned["length"] // args.bin_step) * args.bin_step
            agg = binned.groupby(["sample", "bin"], as_index=False)["count"].sum()
            agg["density"] = agg["count"] / args.bin_step
            agg = agg[(agg["bin"] >= min_len) & (agg["bin"] <= max_len)]
            if args.min_y is not None:
                agg = agg[agg["density"] >= args.min_y]
            if args.max_y is not None:
                agg = agg[agg["density"] <= args.max_y]
            agg["label"] = agg["sample"].map(labels)
            data = pd.concat([agg, medians], ignore_index=True)

            x_scale = alt.Scale(domain=[min_len, max_len])
            line = (
                alt.Chart()
                .transform_filter("!isValid(datum.median)")
                .mark_line(interpolate="step-after", strokeWidth=2, clip=True)
                .encode(
                    x=alt.X("bin:Q", title="Read length (bp)", scale=x_scale),
                    y=alt.Y(
                        "density:Q",
                        stack=None,
                        title="Read count / bp",
                        scale=y_scale,
                    ),
                    color=color,
                )
            )

        rule = (
            alt.Chart()
            .transform_filter("isValid(datum.median)")
            .mark_rule(strokeDash=[6, 4], strokeWidth=1.5, clip=True)
            .encode(
                x=alt.X("median:Q", title="Read length (bp)", scale=x_scale),
                color=color,
            )
        )
        base = alt.layer(line, rule, data=data)

        if args.facet:
            chart = (
                base.properties(width=700, height=200)
                .facet(
                    row=alt.Row(
                        "sample:N",
                        title=None,
                        sort=sample_order,
                        header=alt.Header(labelAlign="left", labelAnchor="start", labelFontSize=12),
                    )
                )
                .resolve_scale(y="independent")
                .properties(title=args.title)
                .configure_legend(titleFontSize=12, labelFontSize=11, labelLimit=0)
                .configure_axis(labelFontSize=11, titleFontSize=12)
                .configure_title(fontSize=14)
            )
        else:
            chart = (
                base.properties(width=800, height=500, title=args.title)
                .configure_legend(titleFontSize=12, labelFontSize=11, labelLimit=0)
                .configure_axis(labelFontSize=11, titleFontSize=12)
                .configure_title(fontSize=14)
            )

        chart.save(args.output, scale_factor=2.0)
        print(f"Plot saved to: {args.output}")

    except Exception as e:
        print(f"Error creating plot: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()
