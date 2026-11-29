        exit 1
    elif [ ! -r "$arch" ]
    then
        echo "Error: El archivo '$arch' no se puede leer."
        exit 1
    fi

    nombre=$(basename "$arch" .faa)
    MUESTRAS+=("$nombre")
    NUM_MUESTRAS=$((NUM_MUESTRAS + 1))
done

if [ "$NUM_MUESTRAS" -lt 2 ]
then
    echo "Error: Se necesitan al menos dos archivos .faa para comparar."
    exit 1
fi

TOTAL_PROT=0
TOTAL_AA=0

# Limpiar cada archivo y extraer secuencias completas y 7-mers únicos
for muestra in "${MUESTRAS[@]}"
do
    arch="./$muestra.faa"

    # Unir cada proteína en una sola línea en mayúsculas y quitar asterisco final
    tr -d '\r' < "$arch" | awk '
        /^>/ { if (seq != "") print seq; seq = ""; next }
        { seq = seq $0 }
        END { if (seq != "") print seq }
    ' | tr 'a-z' 'A-Z' | sed 's/\*$//' > "$CARPETA_SALIDA/$muestra.seqs.tmp"

    n_prot=$(wc -l < "$CARPETA_SALIDA/$muestra.seqs.tmp")
    n_aa=$(tr -d '\n' < "$CARPETA_SALIDA/$muestra.seqs.tmp" | wc -c)
    TOTAL_PROT=$((TOTAL_PROT + n_prot))
    TOTAL_AA=$((TOTAL_AA + n_aa))

    # Secuencias completas únicas de esta muestra
    LC_ALL=C sort -u "$CARPETA_SALIDA/$muestra.seqs.tmp" > "$CARPETA_SALIDA/$muestra.completas.txt"

    # Extraer fragmentos de 7 aminoácidos (7-mers) únicos de esta muestra (rápido)
    awk '
        {
            largo = length($0)
            for (i = 1; i <= largo - 6; i++) {
                print substr($0, i, 7)
            }
        }
    ' "$CARPETA_SALIDA/$muestra.seqs.tmp" | LC_ALL=C sort -u > "$CARPETA_SALIDA/$muestra.7mers_unicos.txt"

    rm -f "$CARPETA_SALIDA/$muestra.seqs.tmp"
done

#-----------------------------------------------------------
# Análisis 1: 7-mers exclusivos por muestra
#-----------------------------------------------------------
# Objetivo: Identificar fragmentos de 7 aa presentes en una sola muestra

LC_ALL=C sort "$CARPETA_SALIDA"/*.7mers_unicos.txt | LC_ALL=C uniq -c | awk '$1 > 1 {print $2}' > "$CARPETA_SALIDA/7mers_repetidos.txt"

for muestra in "${MUESTRAS[@]}"
do
    LC_ALL=C grep -F -x -v -f "$CARPETA_SALIDA/7mers_repetidos.txt" "$CARPETA_SALIDA/$muestra.7mers_unicos.txt" > "$CARPETA_SALIDA/$muestra.7mers_exclusivos.txt" || true
done

#-----------------------------------------------------------
# Análisis 2 y 3: Secuencias completas compartidas y exclusivas
#-----------------------------------------------------------
# Objetivo: Comparar proteínas completas idénticas entre muestras

LC_ALL=C sort "$CARPETA_SALIDA"/*.completas.txt | LC_ALL=C uniq -c > "$CARPETA_SALIDA/conteo_completas.txt"

awk -v n="$NUM_MUESTRAS" '$1 == n {print $2}' "$CARPETA_SALIDA/conteo_completas.txt" > "$CARPETA_SALIDA/compartidas_todas.txt"
awk '$1 == 1 {print $2}' "$CARPETA_SALIDA/conteo_completas.txt" > "$CARPETA_SALIDA/exclusivas_global.txt"

for muestra in "${MUESTRAS[@]}"
do
    LC_ALL=C grep -F -x -f "$CARPETA_SALIDA/exclusivas_global.txt" "$CARPETA_SALIDA/$muestra.completas.txt" > "$CARPETA_SALIDA/$muestra.completas_exclusivas.txt" || true
done

#-----------------------------------------------------------
# Generación del reporte
#-----------------------------------------------------------

cat > "$REPORTE" << EOF
========================================================================================================================
                         R          E          P          O          R          T          E
========================================================================================================================


==============================================
              Métricas iniciales
==============================================

Archivos analizados : $NUM_MUESTRAS
Usuario / Fecha     : $USUARIO | $FECHA
Total proteinas     : $TOTAL_PROT
Total aminoacidos   : $TOTAL_AA


==============================================
   ANÁLISIS 1: 7-MERS EXCLUSIVOS POR MUESTRA
==============================================
EOF

for muestra in "${MUESTRAS[@]}"
do
    tot_7=$(wc -l < "$CARPETA_SALIDA/$muestra.7mers_unicos.txt")
    exc_7=$(wc -l < "$CARPETA_SALIDA/$muestra.7mers_exclusivos.txt")
    pct_7=0
    if [ "$tot_7" -gt 0 ]
    then
        pct_7=$(( (exc_7 * 100) / tot_7 ))
    fi
    echo "Muestra: $muestra | Distintos: $tot_7 | Exclusivos: $exc_7 ($pct_7%)" >> "$REPORTE"
done

cat >> "$REPORTE" << EOF


==============================================
  ANÁLISIS 2: PROTEÍNAS COMPLETAS COMPARTIDAS
==============================================
EOF

tot_comp=$(wc -l < "$CARPETA_SALIDA/conteo_completas.txt")
n_comp=$(wc -l < "$CARPETA_SALIDA/compartidas_todas.txt")
pct_comp=0
if [ "$tot_comp" -gt 0 ]
then
    pct_comp=$(( (n_comp * 100) / tot_comp ))
fi

echo "Presentes en todas ($NUM_MUESTRAS muestras): $n_comp / $tot_comp secuencias distintas ($pct_comp%)" >> "$REPORTE"

cat >> "$REPORTE" << EOF


==============================================
  ANÁLISIS 3: PROTEÍNAS COMPLETAS EXCLUSIVAS
==============================================
EOF

for muestra in "${MUESTRAS[@]}"
do
    tot_m=$(wc -l < "$CARPETA_SALIDA/$muestra.completas.txt")
    exc_m=$(wc -l < "$CARPETA_SALIDA/$muestra.completas_exclusivas.txt")
    pct_m=0
    if [ "$tot_m" -gt 0 ]
    then
        pct_m=$(( (exc_m * 100) / tot_m ))
    fi
    echo "Muestra: $muestra | Distintas: $tot_m | Exclusivas: $exc_m ($pct_m%)" >> "$REPORTE"
done

echo "========================================================================================================================" >> "$REPORTE"

cat "$REPORTE"
