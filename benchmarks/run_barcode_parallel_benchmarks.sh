#!/usr/bin/env bash

set -euo pipefail

OUT="${1:?Provide output directory}"

N="${2:-10000000}"

mkdir -p "$OUT"

BIN=./build/unidex_barcode_parallel_benchmark

for POPULATION in \
    tn5_scale_P1_P3 \
    i7_TruLig_P1_P4
do

    case "$POPULATION" in

        tn5_scale_P1_P3)

            INDEXES=(indexes/tn5_scale_plate{1,2,3}.tsv)
            ;;

        i7_TruLig_P1_P4)

            INDEXES=(indexes/i7_TruLig_plate{1,2,3,4}.tsv)
            ;;
    esac

    for NF in 0 0.001 0.01
    do

        for BACKEND in sparse dense
        do

            for THREADS in 1 2 4 8 16 32
            do

                NAME="${POPULATION}.${BACKEND}.N${NF}.t${THREADS}"

                echo "=== $NAME ==="

                "$BIN" \
                    "$BACKEND" \
                    "$THREADS" \
                    "$N" \
                    "$NF" \
                    1 \
                    "${INDEXES[@]}" \
                    > "$OUT/$NAME.json.tmp"

                mv \
                    "$OUT/$NAME.json.tmp" \
                    "$OUT/$NAME.json"

            done
        done
    done
done

echo "BARCODE_PARALLEL_BENCHMARK=PASS"
