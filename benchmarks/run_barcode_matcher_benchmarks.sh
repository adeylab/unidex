#!/usr/bin/env bash

set -euo pipefail

OUT="${1:?Provide output directory}"

N="${2:-50000}"

mkdir -p "$OUT"

BIN=./build/unidex_barcode_matcher_benchmark

for POPULATION in \
    tn5_scale_P1_P3 \
    i7_TruLig_P1_P4 \
    tn5_mixed_lengths
do

    case "$POPULATION" in

        tn5_scale_P1_P3)
            INDEXES=(indexes/tn5_scale_plate{1,2,3}.tsv)
            ;;

        i7_TruLig_P1_P4)
            INDEXES=(indexes/i7_TruLig_plate{1,2,3,4}.tsv)
            ;;

        tn5_mixed_lengths)
            INDEXES=(
                indexes/tn5_scale_plate{1,2,3}.tsv
                indexes/tn5_ult_plate1.tsv
                indexes/tn5_s3_plate{A,B}.tsv
            )
            ;;
    esac

    for METRIC in hamming edit
    do

        for RADIUS in 1 2
        do

            for BACKEND in direct sparse dense
            do

                NAME="${POPULATION}.${METRIC}.r${RADIUS}.${BACKEND}"

                echo "=== $NAME ==="

                "$BIN" \
                    "$BACKEND" \
                    "$METRIC" \
                    "$RADIUS" \
                    "$N" \
                    "${INDEXES[@]}" \
                    > "$OUT/$NAME.json.tmp"

                mv \
                    "$OUT/$NAME.json.tmp" \
                    "$OUT/$NAME.json"

                echo "PASS: $NAME"

            done
        done
    done
done

echo "BARCODE_MATCHER_BENCHMARKS=PASS"
