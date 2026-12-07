#!/bin/bash
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.
#====================================================================
#  Tmatrix tables generator 
# @authors: Cloé David and Clotilde Augros
#====================================================================

# Variables initialization
MODE=""
NEW_CONF=""
BAND=""
JOBS=1   # number of Tmat processes run in parallel (option -j)
KEEP_TEXT=false  # option --text: keep the text tables, no NetCDF conversion
INTEGRATION="python"  # integration over the PSD: tables_generator/src/tmat_integration.py (or "fortran": TmatInt)
SNOW_PSD_LIST=()  # option --snow-psd: snow PSD options (W23, F07ML, F07TR) integrated in addition to the default PSD
PYTHON="${PYTHON:-python3}"  # Python with xarray and netCDF4, used to convert the tables to NetCDF

# Parameters list
HYDRO_LIST=("cs" "cl" "rr" "ii" "ss" "gg" "hh" "wg" "wh") #"ws"
BAND_LIST=("L" "S" "C" "X" "Ku" "K" "Ka" "W") #
# Types skipped for some bands (not needed for now). Remove an entry to compute those tables again.
declare -A SKIP_TYPES=(["Ku"]="hh wh" ["K"]="hh wh" ["Ka"]="hh wh" ["W"]="hh wh")
MICRO_LIST=("ICE3" "LIMA") #("ICE3" "ICJW" "LIMA" "LIMC")

DEFAULT_MODES=("David2025AMT" "David2026PhD")
DEFAULT_ALIAS="David2026PhD"   # --default is an alias for this configuration


# Paths (relative to this script, so it can be launched from any directory)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PARAM_FOLDER="${SCRIPT_DIR}/tables_generator/param"
TABLE_FOLDER="${SCRIPT_DIR}/tables_generator/tables"
SRC_DIR="${SCRIPT_DIR}/tables_generator/src"
TABLE_IO="${SCRIPT_DIR}/operadar/read/table_io.py"
TMAT_INTEGRATION="${SRC_DIR}/tmat_integration.py"

# Validation functions
validate_value() {
    local -n array=$1
    [[ " ${array[*]} " =~ " ${2} " ]] && return 0
    return 1
}

valid_band() { validate_value BAND_LIST "$1"; }

# Help function
usage() {
    cat <<EOF
Usage:
  PREDEFINED MODE:  $0 --David2025AMT/--David2026PhD --band <value>
                    (--default is an alias for --${DEFAULT_ALIAS})
  NEWCONF MODE:     $0 --newConf <folder_name> --band <value>

Options:
  -j, --jobs <N>    run N Tmat and integration processes in parallel (each computes a
                    block of temperatures), e.g. -j \$(nproc). Default: 1.
  --snow-psd <list> also integrate the snow tables (ss, ws) over these snow PSD options of
                    the schemes, comma-separated: W23 (Wurtz et al. 2023), F07ML, F07TR
                    (Field et al. 2007 mid-latitude, tropical). Tables
                    TmatCoefInt_<scheme>-<option>_<n>M_<band>ss.nc (config option snow_psd).
  --fortran-int     integrate over the PSD with the Fortran TmatInt instead of
                    tables_generator/src/tmat_integration.py (same results; no --snow-psd).
  --text            keep the tables as text files (no conversion to NetCDF; implies
                    --fortran-int). By default each table is converted to <table>.nc (about 10
                    times smaller) and the text file is deleted; this needs a Python with
                    xarray, netCDF4 and scipy (set PYTHON=/path/to/python if not python3).

Bands: ${BAND_LIST[@]}

PREDEFINED modes use param/TmatParam_<band><type>_<mode> and write the tables in tables/<mode>/.
NEWCONF mode copies param/TmatParam_<band><type> to TmatParam_<band><type>_<folder_name>
(edit the base files, or the copies, to change the configuration) and writes the
tables in tables/<folder_name>/.
EOF
    exit 1
}

# Argument parsing
while [[ $# -gt 0 ]]; do
    case "$1" in
        --default|--David2025AMT|--David2026PhD)
            [[ -n "$MODE" ]] && { echo "/!\ Error: mutually exclusive options."; usage; exit 1; }
            MODE="$1"
            if [[ "$MODE" == "--default" ]]; then
                MODE="--${DEFAULT_ALIAS}"
                echo "Note: --default is an alias for ${MODE}."
            fi
            ;;
        --newConf)
            [[ -n "$MODE" ]] && { echo "/!\ Error: mutually exclusive options."; usage; exit 1; }
            MODE="newConf"
            shift
            [[ -z "$1" || "$1" == --* ]] && { echo "/!\ Error: --newConf expect a folder name."; usage; exit 1; }
            NEW_CONF="$1"
            ;;
        -j|--jobs)
            shift
            [[ "$1" =~ ^[1-9][0-9]*$ ]] || { echo "/!\ Error: -j/--jobs expects a positive integer."; exit 1; }
            JOBS="$1"
            ;;
        --text)
            KEEP_TEXT=true
            INTEGRATION="fortran"
            ;;
        --fortran-int)
            INTEGRATION="fortran"
            ;;
        --snow-psd)
            shift
            IFS=, read -r -a SNOW_PSD_LIST <<< "$1"
            for psd in "${SNOW_PSD_LIST[@]}"; do
                [[ " W23 F07ML F07TR " == *" $psd "* ]] || { echo "/!\ Error: --snow-psd expects W23, F07ML and/or F07TR, got '$psd'."; exit 1; }
            done
            ;;
        --band)
            shift
            valid_band "$1" || { echo "/!\ Error: invalid band. Expect one of the following : ${BAND_LIST[*]}"; exit 1; }
            BAND="$1"
            ;;
        *)
            echo "/!\ Unknown option: $1"
            usage
            exit 1;
            ;;
    esac
    shift
done

# Validation checks
[[ -z "$MODE" || -z "$BAND" ]] && usage


# Run Tmat for one parameter file, split over $JOBS processes (blocks of temperatures).
# Each process writes its own files; they are then concatenated in temperature order
# (Tmat writes the header for the full range, so only the first block keeps it).
# Usage: run_tmat <param file> <output TmatCoefDiff> <output TmatResu> <log file>
run_tmat() {
    local param="$1" out="$2" resu="$3" log="$4"
    local ntc
    ntc=$(awk -F: '/^Tcmin:/{a=$2} /^Tcmax:/{b=$2} /^Tcstep:/{c=$2} END{printf "%d", (b-a)/c+1.5}' "$param")
    local njobs=$(( JOBS < ntc ? JOBS : ntc ))
    local chunk=$(( (ntc + njobs - 1) / njobs ))
    local tmp
    tmp=$(mktemp -d "${out}.tmp.XXXXXX")
    local pids=() j first last status=0
    njobs=$(( (ntc + chunk - 1) / chunk ))
    echo "Tmat: ${ntc} temperatures in ${njobs} process(es), log in ${log}"
    for (( j=0; j<njobs; j++ )); do
        first=$(( j * chunk ))
        last=$(( first + chunk - 1 ))
        (( last > ntc - 1 )) && last=$(( ntc - 1 ))
        ( cd "$SRC_DIR" && ./Tmat "$param" "$tmp/coef_$j" "$tmp/resu_$j" "$first" "$last" ) > "$tmp/log_$j" 2>&1 &
        pids+=($!)
    done
    for (( j=0; j<njobs; j++ )); do
        wait "${pids[$j]}" || status=1
    done
    : > "$log"
    for (( j=0; j<njobs; j++ )); do
        echo "===== Tmat block $j" >> "$log"
        cat "$tmp/log_$j" >> "$log"
    done
    if [[ $status -eq 0 ]]; then
        { cat "$tmp/coef_0"; for (( j=1; j<njobs; j++ )); do tail -n +4 "$tmp/coef_$j"; done; } > "$out"
        { cat "$tmp/resu_0"; for (( j=1; j<njobs; j++ )); do tail -n +2 "$tmp/resu_$j"; done; } > "$resu"
    else
        grep -h -iE "error|convergence|terminated" "$tmp"/log_* | sort -u | head -5
    fi
    rm -rf "$tmp"
    return $status
}

# Run TmatInt for one type and scheme, split over $JOBS processes (blocks of temperatures).
# Usage: run_tmatint <output subfolder> <type> <micro> <moment> <output TmatCoefInt>
run_tmatint() {
    local repo="$1" h="$2" micro="$3" moment="$4" out="$5"
    local coefdiff="${TABLE_FOLDER}/${repo}/TmatCoefDiff_${BAND}${h}"
    local ntc
    ntc=$(sed -n 2p "$coefdiff" | awk '{printf "%d", ($14-$12)/$13+1.5}')
    local njobs=$(( JOBS < ntc ? JOBS : ntc ))
    local chunk=$(( (ntc + njobs - 1) / njobs ))
    njobs=$(( (ntc + chunk - 1) / chunk ))
    local tmp
    tmp=$(mktemp -d "${out}.tmp.XXXXXX")
    local pids=() j first last status=0
    for (( j=0; j<njobs; j++ )); do
        first=$(( j * chunk ))
        last=$(( first + chunk - 1 ))
        (( last > ntc - 1 )) && last=$(( ntc - 1 ))
        "$SRC_DIR/TmatInt" "$SRC_DIR" "$repo" "$h" "$BAND" "$micro" "$moment" "$first" "$last" "$tmp/int_$j" \
            > "$tmp/log_$j" 2>&1 &
        pids+=($!)
    done
    for (( j=0; j<njobs; j++ )); do
        wait "${pids[$j]}" || status=1
    done
    if [[ $status -eq 0 ]]; then
        { cat "$tmp/int_0"; for (( j=1; j<njobs; j++ )); do tail -n +4 "$tmp/int_$j"; done; } > "$out"
    else
        cat "$tmp"/log_* | grep -iE "error|not found" | sort -u | head -5
    fi
    rm -rf "$tmp"
    return $status
}

# Integration over the PSD with tables_generator/src/tmat_integration.py (reads TmatCoefDiff_<band><type>.nc)
# Usage: run_python_int <output subfolder> <type> <micro> <moment> <snow PSD or ""> <output TmatCoefInt .nc> <log>
run_python_int() {
    local repo="$1" h="$2" micro="$3" moment="$4" psd="$5" out="$6" log="$7"
    local opt=()
    [[ -n "$psd" ]] && opt=(--snow-psd "$psd")
    "$PYTHON" "$TMAT_INTEGRATION" "${TABLE_FOLDER}/${repo}" "$h" "$BAND" "$micro" "$moment" "${opt[@]}" \
        --jobs "$JOBS" --out "$out" > "$log" 2>&1 || { tail -5 "$log"; return 1; }
}

# Integrated tables of one type: "<table name>:<scheme>:<snow PSD>" (snow PSD options for ss and ws only)
# Usage: int_targets <type>
int_targets() {
    local h="$1" micro psd
    for micro in "${MICRO_LIST[@]}"; do
        echo "${micro}:${micro}:"
        if [[ "$h" == "ss" || "$h" == "ws" ]]; then
            for psd in "${SNOW_PSD_LIST[@]}"; do echo "${micro}-${psd}:${micro}:${psd}"; done
        fi
    done
}

# Convert a text table to NetCDF (<table>.nc) and delete the text file, unless --text
to_netcdf() {
    [[ $KEEP_TEXT == true ]] && return 0
    "$PYTHON" "$TABLE_IO" to-netcdf "$1" > /dev/null || { echo "/!\ Error: conversion of $1 to NetCDF failed (text file kept)"; return 1; }
}

# Core table generation function
FAILURES=0

generate_tables() {
    local output_subfolder="$1"
    local is_special_mode=false

    # Check if special mode
    if [[ " ${DEFAULT_MODES[@]} " =~ " ${output_subfolder} " ]]; then
        is_special_mode=true
        if ! compgen -G "${PARAM_FOLDER}/TmatParam_${BAND}??_${output_subfolder}" > /dev/null; then
            local bands
            bands=$(ls "${PARAM_FOLDER}" | sed -n "s/^TmatParam_\([A-Za-z]*\)[a-z][a-z]_${output_subfolder}\$/\1/p" | sort -u | tr '\n' ' ')
            echo "/!\\ Error: the ${output_subfolder} configuration has no parameter files for ${BAND} band."
            echo "    Bands available for ${output_subfolder}: ${bands:-none}. Other configurations: ${DEFAULT_MODES[*]}."
            return 1
        fi
        mode_type="PREDEFINED"
        mode_desc="with the predefined parameter files TmatParam_${BAND}<type>_${output_subfolder}"
    else
        mode_type="NEW CONFIGURATION"
        mode_desc="from the base parameter files TmatParam_${BAND}<type>"
    fi

    echo "====================================================================="
    echo "                ${mode_type} MODE - ${output_subfolder}              "
    echo "====================================================================="
    echo -e "Generating tables for all hydrometeor types ${mode_desc}"
    echo "Results will be stored in: ${TABLE_FOLDER}/${output_subfolder}/"
    echo ""
    echo "/!\ Table generation may take several hours..."

    mkdir -p "${TABLE_FOLDER}/${output_subfolder}"

    for H in "${HYDRO_LIST[@]}"; do
        if [[ " ${SKIP_TYPES[$BAND]:-} " == *" $H "* ]]; then
            echo -e "\n================ SKIPPING ${H} (not computed for ${BAND} band, see SKIP_TYPES) ==="
            continue
        fi
        echo -e "\n================ PROCESSING ${H} ============================="

        if [[ $is_special_mode == true ]]; then
            # Specialized modes: files in param/ with the mode name as extension
            PARAM_FILE="${PARAM_FOLDER}/TmatParam_${BAND}${H}_${output_subfolder}"
            if [[ ! -f "$PARAM_FILE" ]]; then
                echo "Error: Parameter file not found: $PARAM_FILE"
                FAILURES=$((FAILURES+1))
                continue
            fi
        else
            # New configuration: copy of the base file (without extension), kept for traceability
            local base_file="${PARAM_FOLDER}/TmatParam_${BAND}${H}"
            PARAM_FILE="${base_file}_${output_subfolder}"
            if [[ ! -f "$PARAM_FILE" ]]; then
                if [[ ! -f "$base_file" ]]; then
                    echo "Error: Base parameter file not found: $base_file"
                    FAILURES=$((FAILURES+1))
                    continue
                fi
                cp "$base_file" "$PARAM_FILE"
            fi
        fi

        # Scattering coefficients as a function of the diameter (Tmat), if not already there
        local coefdiff="${TABLE_FOLDER}/${output_subfolder}/TmatCoefDiff_${BAND}${H}"
        local missing_int=false target NAME PSD
        for target in $(int_targets "$H"); do
            IFS=: read -r NAME MICRO PSD <<< "$target"
            MOMENT=$(grep "^${MICRO}" "$PARAM_FILE" | cut -d: -f2)
            OUT_FILE="${TABLE_FOLDER}/${output_subfolder}/TmatCoefInt_${NAME}_${MOMENT}_${BAND}${H}"
            [[ -f "$OUT_FILE" || -f "$OUT_FILE.nc" ]] || missing_int=true
        done
        if [[ $INTEGRATION == fortran && ! -f "$coefdiff" && -f "$coefdiff.nc" && $missing_int == true ]]; then
            # TmatInt reads the text file: write it back from the NetCDF file
            echo "Writing $coefdiff from $coefdiff.nc for TmatInt"
            "$PYTHON" "$TABLE_IO" to-text "$coefdiff.nc" "$coefdiff" > /dev/null || {
                echo "Failed to write $coefdiff from the NetCDF file"; FAILURES=$((FAILURES+1)); continue; }
        fi
        if [[ ! -f "$coefdiff" && ! -f "$coefdiff.nc" ]]; then
            if run_tmat "$PARAM_FILE" "$coefdiff.part" \
                        "${TABLE_FOLDER}/${output_subfolder}/TmatResu_${BAND}${H}" \
                        "${TABLE_FOLDER}/${output_subfolder}/Tmat_${BAND}${H}.log"; then
                mv "$coefdiff.part" "$coefdiff"
            else
                rm -f "$coefdiff.part"
                echo "Failed to compute the scattering coefficients for ${H} (Tmat)"
                FAILURES=$((FAILURES+1))
                continue
            fi
        else
            echo "Using existing table: $coefdiff"
        fi

        # The Python integration reads the NetCDF TmatCoefDiff table
        if [[ $INTEGRATION == python && -f "$coefdiff" && ! -f "$coefdiff.nc" && $missing_int == true ]]; then
            "$PYTHON" "$TABLE_IO" to-netcdf "$coefdiff" --keep-text > /dev/null || {
                echo "Failed to write $coefdiff.nc"; FAILURES=$((FAILURES+1)); continue; }
        fi

        # Integration over the PSD for each microphysics scheme (and snow PSD option)
        for target in $(int_targets "$H"); do
            IFS=: read -r NAME MICRO PSD <<< "$target"
            MOMENT=$(grep "^${MICRO}" "$PARAM_FILE" | cut -d: -f2)
            OUT_FILE="${TABLE_FOLDER}/${output_subfolder}/TmatCoefInt_${NAME}_${MOMENT}_${BAND}${H}"

            if [[ -f "$OUT_FILE" && ! -f "$OUT_FILE.nc" && $KEEP_TEXT == false ]]; then
                to_netcdf "$OUT_FILE" || FAILURES=$((FAILURES+1))  # text table left by an earlier run
            elif [[ ! -f "$OUT_FILE" && ! -f "$OUT_FILE.nc" && $INTEGRATION == python ]]; then
                if run_python_int "$output_subfolder" "$H" "$MICRO" "$MOMENT" "$PSD" "$OUT_FILE.nc" \
                                  "${TABLE_FOLDER}/${output_subfolder}/TmatInt_${NAME}_${BAND}${H}.log"; then
                    echo "Successfully generated tables for ${H} with ${NAME} microphysics"
                else
                    echo "Failed to generate tables for ${H} with ${NAME}"
                    FAILURES=$((FAILURES+1))
                fi
            elif [[ ! -f "$OUT_FILE" && ! -f "$OUT_FILE.nc" && -n "$PSD" ]]; then
                echo "Skipping ${NAME} for ${H}: snow PSD options need the Python integration (no --fortran-int/--text)"
            elif [[ ! -f "$OUT_FILE" && ! -f "$OUT_FILE.nc" ]]; then
                if run_tmatint "$output_subfolder" "$H" "$MICRO" "$MOMENT" "$OUT_FILE" && to_netcdf "$OUT_FILE"; then
                    echo "Successfully generated tables for ${H} with ${MICRO} microphysics"
                else
                    echo "Failed to generate tables for ${H} with ${MICRO}"
                    FAILURES=$((FAILURES+1))
                fi
            else
                echo "Using existing table: $OUT_FILE"
            fi
        done

        # The text TmatCoefDiff file is no longer needed once all the TmatCoefInt tables exist
        missing_int=false
        for target in $(int_targets "$H"); do
            IFS=: read -r NAME MICRO PSD <<< "$target"
            [[ -n "$PSD" && $INTEGRATION == fortran ]] && continue
            MOMENT=$(grep "^${MICRO}" "$PARAM_FILE" | cut -d: -f2)
            OUT_FILE="${TABLE_FOLDER}/${output_subfolder}/TmatCoefInt_${NAME}_${MOMENT}_${BAND}${H}"
            [[ -f "$OUT_FILE.nc" ]] || missing_int=true
        done
        if [[ -f "$coefdiff" && $KEEP_TEXT == false && $missing_int == false ]]; then
            if [[ -f "$coefdiff.nc" ]]; then
                rm -f "$coefdiff"
            else
                to_netcdf "$coefdiff" || FAILURES=$((FAILURES+1))
            fi
        fi
    done

    echo ""
    if [[ $FAILURES -gt 0 ]]; then
        echo "/!\ ${FAILURES} step(s) failed, see the messages above."
        return 1
    fi
    echo "All tables are in ${TABLE_FOLDER}/${output_subfolder}/"
}

# The Fortran programs are not in git: they must be compiled once (and again after a change of the sources)
PROGS=(Tmat)
[[ $INTEGRATION == fortran ]] && PROGS+=(TmatInt)
for prog in "${PROGS[@]}"; do
    if [[ ! -x "${SRC_DIR}/${prog}" ]]; then
        echo "/!\ Error: ${SRC_DIR}/${prog} not found. Compile the programs first:"
        echo "    cd ${SRC_DIR} && make -f makefile_createTable && make -f makefile_integrationOverPsd"
        exit 1
    fi
done

# The conversion to NetCDF needs xarray and netCDF4
if [[ $KEEP_TEXT == false ]] && ! "$PYTHON" -c "import xarray, netCDF4, scipy" 2>/dev/null; then
    echo "/!\ Error: '$PYTHON' cannot import xarray, netCDF4 and scipy, needed to integrate and write the tables in NetCDF."
    echo "    Activate the operadar environment, set PYTHON=/path/to/python, or use --text to keep text tables."
    exit 1
fi

# Main execution
case "$MODE" in
    --David2025AMT|--David2026PhD)
        generate_tables "${MODE#--}" || exit 1  # removes -- to get the name only
        ;;
    newConf)
        generate_tables "$NEW_CONF" || exit 1  # Personnalized config
        ;;
esac
