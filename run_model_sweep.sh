# #!/usr/bin/env bash
# # =============================================
# #  Automated parameter sweep for tumour model
# # =============================================

# # ==== CONFIGURATION ====

# BASE_PATH=$(pwd)
# input_dir="Input_Data"
# base_output="DATA"
# csv_file="param_sweep.csv"

# # ==== ASK USER ====
# echo "Select simulation mode:"
# echo "1) Deterministic only"
# echo "2) Stochastic only"
# echo "3) Both deterministic and stochastic"
# read -p "Choice (1-3): " mode

# if [[ "$mode" == "2" || "$mode" == "3" ]]; then
#     read -p "Number of stochastic simulations per parameter: " n_stoch
# else
#     n_stoch=0
# fi

# # ==== PREPARE GLOBAL OUTPUT ====
# timestamp=$(date +"%d%m%y_%H%M%S")
# results_dir="${base_output}/${timestamp}"
# mkdir -p "$results_dir"
# mkdir -p "$results_dir/Input_Data"

# cp "$input_dir"/* "$results_dir/Input_Data"

# det_dir="$results_dir/Coarse_Grained"
# stoch_dir="$results_dir/Stochastic"
# mkdir -p "$det_dir" "$stoch_dir"

# # ==== COMPILE ====
# echo "Compiling codes..."
# gcc Coarse_Grained/Main.c Coarse_Grained/Read.c Coarse_Grained/Solver.c Coarse_Grained/Utilities.c -lgsl -lgslcblas -lm -o EXE_Coarse_Grained
# gcc Stochastic/Main.c Stochastic/Read.c Stochastic/Solver.c Stochastic/Utilities.c Stochastic/Gillespie.c -lgsl -lgslcblas -lm -o EXE_Stochastic

# # ==== READ CSV AND LAUNCH JOBS ====
# echo "Reading parameter combinations from $csv_file ..."
# tail -n +2 "$csv_file" | while IFS=',' read -r survival_fraction therapy_interval; do
#     combo_name="survival_rate_${survival_fraction}_therapy_interval_${therapy_interval}"
#     echo "→ Running combination: survival_fraction=$survival_fraction, therapy_interval=$therapy_interval"

#     # Update parameters file for this combo
#     sim_dir_det="$det_dir/$combo_name"
#     sim_dir_stoch="$stoch_dir/$combo_name"
#     mkdir -p "$sim_dir_det" "$sim_dir_stoch"

#     # Copy inputs
#     cp "$results_dir/Input_Data"/* "$sim_dir_det/"
#     cp "$results_dir/Input_Data"/* "$sim_dir_stoch/"

#     # Modify parameters.ini for both
#     sed -i "s/^\(therapy_interval\s*=\s*\).*/\1${therapy_interval}/" "$sim_dir_det/parameters.ini"
#     sed -i "s/^\(fs\s*=\s*\).*/\1${survival_fraction}/" "$sim_dir_det/parameters.ini"
#     cp "$sim_dir_det/parameters.ini" "$sim_dir_stoch/parameters.ini"

#     # ---- Run Deterministic ----
#     if [[ "$mode" == "1" || "$mode" == "3" ]]; then
#         cd "$sim_dir_det"
#         nohup "${BASE_PATH}/EXE_Coarse_Grained" pop80 oxy100 population1_parameters.ini population2_parameters.ini parameters.ini damaged80 a > log_det.txt 2>&1 &
#         cd - >/dev/null
#     fi

#     # ---- Run Stochastic ----
#     if [[ "$mode" == "2" || "$mode" == "3" ]]; then
#         for ((i=1; i<=n_stoch; i++)); do
#             sim_subdir="${sim_dir_stoch}/sim_${i}"
#             mkdir -p "$sim_subdir"
#             cp "$sim_dir_stoch"/* "$sim_subdir/"
#             cd "$sim_subdir"
#             nohup "${BASE_PATH}/EXE_Stochastic" pop100 oxy100 population1_parameters.ini population2_parameters.ini parameters.ini damaged80 a > log_stoch.txt 2>&1 &
#             cd - >/dev/null
#             sleep 1
#         done
#     fi

# done

# # ==== LOG ====
# echo "Run timestamp: $timestamp" > "$results_dir/run_info.txt"
# echo "Mode selected: $mode" >> "$results_dir/run_info.txt"
# echo "Stochastic simulations per parameter: $n_stoch" >> "$results_dir/run_info.txt"
# echo "All parameter combinations launched from $csv_file" >> "$results_dir/run_info.txt"

# echo "All simulations started. Results in: $results_dir"
#!/usr/bin/env bash
# =============================================
#  Automated parameter sweep for tumour model
#  -> Cada simulación guarda solo sus inputs en Inputs/
# =============================================

# ==== CONFIGURACIÓN ====
BASE_PATH=$(pwd)
input_dir="Input_Data"
base_output="DATA"
csv_file="param_sweep2.csv"

# ==== NOMBRES DE FICHEROS USADOS (ajústalos si cambian) ====
# Determinista:
DET_POP="pop80"
DET_DAM="damaged80"
# Estocástico:
STO_POP="pop100"
STO_DAM="damaged80"
# Comunes:
OXY="oxy100"
P1="population1_parameters.ini"
P2="population2_parameters.ini"
PARAMS="parameters.ini"
LAST_ARG="a"

# ==== PREGUNTAS AL USUARIO ====
echo "Select simulation mode:"
echo "1) Deterministic only"
echo "2) Stochastic only"
echo "3) Both deterministic and stochastic"
read -p "Choice (1-3): " mode

if [[ "$mode" == "2" || "$mode" == "3" ]]; then
    read -p "Number of stochastic simulations per parameter: " n_stoch
else
    n_stoch=0
fi

# ==== PREPARAR SALIDA GLOBAL ====
timestamp=$(date +"%d%m%y_%H%M%S")
results_dir="${base_output}/${timestamp}"
mkdir -p "$results_dir"

det_dir="$results_dir/Coarse_Grained"
stoch_dir="$results_dir/Stochastic"
mkdir -p "$det_dir" "$stoch_dir"

# ==== COMPILACIÓN ====
echo "Compiling codes..."
gcc -O2 Coarse_Grained/Main.c Coarse_Grained/Read.c Coarse_Grained/Solver.c Coarse_Grained/Utilities.c -lgsl -lgslcblas -lm -o EXE_Coarse_Grained
gcc -O2 Stochastic/Main.c Stochastic/Read.c Stochastic/Solver.c Stochastic/Utilities.c Stochastic/Gillespie.c -lgsl -lgslcblas -lm -o EXE_Stochastic

# ==== HELPERS ====

# Cambia SOLO números (float/int con signos/exponente) en 'name = valor' del INI
# Uso: set_param <ruta/parameters.ini> <nombre_param> <valor>
set_param () {
    local file="$1"; local name="$2"; local val="$3"
    sed -i -E "s|^(${name}[[:space:]]*=[[:space:]]*)[0-9.eE+-]+|\1${val}|" "$file"
}

# Copia SOLO los inputs requeridos a sim_dir/Inputs, fallando si falta alguno
# Uso: stage_inputs <sim_dir> <lista_de_ficheros_relativos>
stage_inputs () {
    local sim_dir="$1"; shift
    local dest="$sim_dir/Inputs"
    mkdir -p "$dest"
    for f in "$@"; do
        if [[ ! -f "$input_dir/$f" ]]; then
            echo "ERROR: falta '$input_dir/$f' requerido por la simulación." >&2
            exit 1
        fi
        cp "$input_dir/$f" "$dest/"
    done
}

# Trim sencillo (opcional, por si el CSV tiene espacios)
trim () { printf "%s" "$1" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//'; }

# ==== LEER CSV Y LANZAR SIMULACIONES ====
if [[ ! -f "$csv_file" ]]; then
  echo "ERROR: No existe '$csv_file'." >&2
  exit 1
fi

echo "Reading parameter combinations from $csv_file ..."
tail -n +2 "$csv_file" | while IFS=',' read -r survival_fraction therapy_interval; do
    # limpiar espacios si vienen en el CSV
    survival_fraction="$(trim "${survival_fraction}")"
    therapy_interval="$(trim "${therapy_interval}")"

    # saltar líneas vacías
    if [[ -z "$survival_fraction" || -z "$therapy_interval" ]]; then
        continue
    fi

    combo_name="survival_rate_${survival_fraction}_therapy_interval_${therapy_interval}"
    echo "→ Running combination: survival_fraction=$survival_fraction, therapy_interval=$therapy_interval"

    sim_dir_det="${det_dir}/${combo_name}"
    sim_dir_stoch="${stoch_dir}/${combo_name}"
    mkdir -p "$sim_dir_det" "$sim_dir_stoch"

    # ---- Deterministic ----
    if [[ "$mode" == "1" || "$mode" == "3" ]]; then
        # Copiar SOLO inputs necesarios a Inputs/
        stage_inputs "$sim_dir_det" "$DET_POP" "$OXY" "$P1" "$P2" "$PARAMS" "$DET_DAM"
        # Ajustar parámetros en el INI de esta simulación
        set_param "$sim_dir_det/Inputs/$PARAMS" "therapy_interval" "$therapy_interval"
        set_param "$sim_dir_det/Inputs/$PARAMS" "fs" "$survival_fraction"

        (
            cd "$sim_dir_det"
            nohup "${BASE_PATH}/EXE_Coarse_Grained" \
                "Inputs/$DET_POP" "Inputs/$OXY" \
                "Inputs/$P1" "Inputs/$P2" "Inputs/$PARAMS" \
                "Inputs/$DET_DAM" "$LAST_ARG" \
                > log_det.txt 2>&1 &
        )
    fi

    # ---- Stochastic ----
    if [[ "$mode" == "2" || "$mode" == "3" ]]; then
        for ((i=1; i<=n_stoch; i++)); do
            sim_subdir="${sim_dir_stoch}/sim_${i}"
            mkdir -p "$sim_subdir"

            # inputs de CADA sim estocástica
            stage_inputs "$sim_subdir" "$STO_POP" "$OXY" "$P1" "$P2" "$PARAMS" "$STO_DAM"
            set_param "$sim_subdir/Inputs/$PARAMS" "therapy_interval" "$therapy_interval"
            set_param "$sim_subdir/Inputs/$PARAMS" "fs" "$survival_fraction"

            (
                cd "$sim_subdir"
                nohup "${BASE_PATH}/EXE_Stochastic" \
                    "Inputs/$STO_POP" "Inputs/$OXY" \
                    "Inputs/$P1" "Inputs/$P2" "Inputs/$PARAMS" \
                    "Inputs/$STO_DAM" "$LAST_ARG" \
                    > "log_stoch.txt" 2>&1 &
            )
            sleep 1
        done
    fi
done

# ==== LOG GLOBAL ====
{
  echo "Run timestamp: $timestamp"
  echo "Mode selected: $mode (1=det, 2=stoch, 3=both)"
  echo "Stochastic simulations per parameter: $n_stoch"
  echo "CSV source: $csv_file"
  echo "Deterministic inputs: $DET_POP $OXY $P1 $P2 $PARAMS $DET_DAM"
  echo "Stochastic inputs:   $STO_POP $OXY $P1 $P2 $PARAMS $STO_DAM"
  echo "Inputs guardados por simulación bajo 'Inputs/' en cada carpeta."
} > "$results_dir/run_info.txt"

echo "All simulations started. Results in: $results_dir"
