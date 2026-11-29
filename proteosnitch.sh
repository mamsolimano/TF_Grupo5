#!/bin/bash
# proteosnitch.sh
# Autores: Macarena Muñoz y Adriano Gomez
# Uso: bash proteosnitch.sh archivo.faa

mkdir -p resultados_proteosnitch

#-----------------------------------------------------------
# Variables compartidas y Validación del archivo de entrada
#-----------------------------------------------------------

ARCHIVO="$1"
FECHA=$(date +"%Y-%m-%d %H:%M:%S")
USUARIO=$(whoami)
REPORTE="reporte_proteoseeker.txt"


if [ $# -lt 1 ]
then
    echo "Error: Falta indicar el archivo .faa."
    exit 1
elif [ ! -f "$ARCHIVO" ]
then
    echo "Error: El archivo '$ARCHIVO' no existe."
    exit 1
elif [ ! -s "$ARCHIVO" ]
then
    echo "Error: El archivo '$ARCHIVO' esta vacio."
    exit 1
fi


TOTAL_PROT=$(grep -c "^>" "$ARCHIVO")
SEQ_TOTAL=$(grep -v "^>" "$ARCHIVO" | tr -d '\n' | tr 'a-z' 'A-Z')
TOTAL_AA=${#SEQ_TOTAL}


#------------------------------------------------
# Análisis 1: estabilidad y cisteínas
#------------------------------------------------
# Objetivo: Calcular el % de cisteínas global

TOTAL_C=$(echo -n "$SEQ_TOTAL" | grep -o "C" | wc -l)
PCT_C=$(echo "scale=2; ($TOTAL_C * 100) / $TOTAL_AA" | bc)


if [ "$(echo "$PCT_C > 1.5" | bc)" -eq 1 ]
then
    DIAG_CYS="> 1.5% -> Posibles puentes disulfuro y proteccion a estres"
else
    DIAG_CYS="<= 1.5% -> Ambiente intracelular"
fi



#------------------------------------------------------------------
# Análisis 2: Destino N-Terminal (Aminoácidos Hidrofóbicos L. I, V)
#------------------------------------------------------------------
# Objetivo: Evaluar potenciales proteínas de membrana

NTERM="${SEQ_TOTAL:0:25}"
LARGO_NTERM=${#NTERM}
TOTAL_LIV=$(echo -n "$NTERM" | grep -o "[LIV]" | wc -l)
PCT_LIV=$(echo "scale=2; ($TOTAL_LIV * 100) / $LARGO_NTERM" | bc)

ENTERO_LIV=${PCT_LIV%.*}

if [ "$ENTERO_LIV" -gt 30 ]
then
    DIAG_MEM="> 30% -> Potencial proteina de membrana / senal"
else
    DIAG_MEM="<= 30% -> Menor proporcion hidrofobica N-terminal"
fi


#--------------------------------------------------------------------
# Análisis 3: Balance electrostático (AA Básicos K,R,H vs. Ácidos D,E
#--------------------------------------------------------------------
# Objetivo: Predecir interacción molecular
echo ""

TOTAL_KRH=$(echo -n "$SEQ_TOTAL" | grep -o "[KRH]" | wc -l)
TOTAL_DE=$(echo -n "$SEQ_TOTAL" | grep -o "[DE]" | wc -l)
DIF_CARGA=$((TOTAL_KRH - TOTAL_DE))
CARGA_PCT=$(echo "scale=2; ($DIF_CARGA * 100) / $TOTAL_AA" | bc)

if [ "$DIF_CARGA" -gt 0 ]
then
    DIAG_CARGA="Sesgo cationico (+) -> Posible afinidad a acidos nucleicos"
elif [ "$DIF_CARGA" -lt 0 ]
then
    DIAG_CARGA="Sesgo anionico (-) -> Mayor solubilidad en medio acuoso y repulsion frente a moleculas negativas"
else
    DIAG_CARGA="Balance neutro (0)"
fi

cat > $REPORTE << EOF
========================================================================================================================
                         R          E          P          O          R          T          E
========================================================================================================================


==========================================
            Métricas iniciales
==========================================

Archivo analizado : $ARCHIVO
Usuario / Fecha   : $USUARIO | $FECHA
Total proteinas   : $TOTAL_PROT
Total aminoacidos : $TOTAL_AA


==========================================
         ESTABILIDAD Y CISTEÍNAS
==========================================

Cisteinas totales : $TOTAL_C ($PCT_C% del proteoma)
Diagnostico       : $DIAG_CYS


==========================================
            DESTINO N-TERMINAL
==========================================

Residuos L,I,V    : $TOTAL_LIV / $LARGO_NTERM ($PCT_LIV%)
Diagnostico       : $DIAG_MEM


==========================================
          Balance electrostático
==========================================

Positivos (K,R,H) : $TOTAL_KRH | Negativos (D,E): $TOTAL_DE
Carga neta        : $DIF_CARGA ($CARGA_PCT%)
Diagnostico       : $DIAG_CARGA


========================================================================================================================
EOF
cat $REPORTE






