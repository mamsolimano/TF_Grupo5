# TF_Grupo5: ProteoSnitch y ProteoSpy

Dos scripts en Bash que analizan proteomas de *Escherichia coli* en formato FASTA de aminoácidos (`.faa`).

- **Curso:** Principios de Programación Bioinformática (1ABL0053), UPC, 2026-2
- **Docentes:** Dr. Frank Guzman / MSc. Manuel Ramirez
- **Grupo:** 5
- **Formato asignado:** `.faa`

## Descripción

El proteoma es el conjunto de proteínas de un organismo, es decir, el producto final de la expresión génica. Con la secuencia de aminoácidos se pueden calcular propiedades que dan pistas sobre cómo se comportan las proteínas. Los dos scripts usan solo comandos de Bash (`grep`, `awk`, `sed`, `sort`, `uniq`, `wc`, `tr`), variables, arreglos, `if` y `for`.

**Script 1: `proteosnitch.sh`** analiza **un** proteoma y hace tres análisis:
```
1. Porcentaje de cisteínas (estabilidad estructural):
```
Cuenta cuántas cisteínas hay respecto al total de aminoácidos. Si el porcentaje supera cierto umbral (> 1%), sugiere mayor posibilidad de enlaces disulfuro o respuesta a estrés; si es menor, apunta más a un entorno intracelular o a organismos mesófilos comunes --> grupos tiol (-SH) reducidos.

```
2. Porcentaje de aminoácidos hidrofóbicos en el extremo N-terminal (destino celular, parecido a SignalP):
```
Toma los primeros 25 aminoácidos de la primera proteína del archivo y ve qué proporción son residuos hidrofóbicos (L, I, V). Es una aproximación composicional inspirada en cómo funcionan predictores como SignalP para notar regiones hidrofóbicas al inicio.

```
3. Balance electrostático y carga neta del proteoma:
```

Resta los residuos cargados negativamente (D, E) a los positivamente cargados (K, R, H). Si sale positivo, hay sesgo catiónico (posible afinidad hacia moléculas cargadas negativamente como ácidos nucleicos); si sale negativo, sesgo aniónico (mayor solubilidad en agua).


**Script 2: `proteospy.sh`** compara **varios** proteomas y hace tres análisis:
```
1. Fragmentos de 7 aminoácidos (7-mers) exclusivos de cada muestra:
```
Corta cada proteína en secuencias de 7 aminoácidos y revisa cuáles aparecen en una sola cepa y no en las demás. Sirve detectar diferencias locales (cambios puntuales) de forma parecida a cómo BLASTp busca coincidencias cortas iniciales, pero sin hacer alineamientos.

```
2. Proteínas completas compartidas por todas las muestras.
```

Mira las proteínas enteras y cuenta cuáles aparecen exactamente iguales en todas las muestras comparadas. Como pide identidad 100% de toda la secuencia, si una proteína cambia aunque sea en un aminoácido, ya no entra aquí.

```
3. Proteínas completas exclusivas de cada muestra.
```

Identifica las proteínas completas que aparecen en una sola muestra y no en las otras.


Se usan tres cepas de *E. coli*:
- **K-12:** cepa de laboratorio, no patógena.
- **Sakai (O157:H7):** cepa patógena que causa diarrea sanguinolenta y síndrome urémico hemolítico (daño de vasos sanguíneos)
- **Nissle 1917:** cepa probiótica intestinal.

**Importante**: Los resultados son hipótesis basadas en la composición del o los archivos .faa, no se están evaluando otros factores importantes como la estructura tridimencional, dominios específicos o variaciones de pH.

## Requisitos

- Linux con Bash 4.3 o superior [1,2].
- Los comandos `awk`, `sed`, `grep`, `sort`, `uniq`, `wc` y `tr`, que ya vienen instalados en Linux.
- Dar permisos de ejecución a los scripts (chmod +x script.sh)

Para revisar la sintaxis de los scripts:

```bash
bash -n proteosnitch.sh
bash -n proteospy.sh
```

## Uso

### Script 1: proteosnitch.sh

Recibe un archivo `.faa` como argumento:

```bash
bash proteosnitch.sh archivo.faa
```

**Análisis 1: cisteínas.** Cuenta las cisteínas (C) y calcula su porcentaje respecto al total de aminoácidos [1]:

```
% C = (total de C / total de aminoácidos) x 100
```

Si el resultado es menor o igual a 1% el diagnóstico es ambiente intracelular reductor; si es mayor, posibles puentes disulfuro y protección frente al estrés.

**Análisis 2: extremo N-terminal.** Toma los primeros 25 aminoácidos con `${SEQ_TOTAL:0:25}`, cuenta los hidrofóbicos L, I y V, y calcula su porcentaje [3]:

```
% hidrofóbicos = (L + I + V en los primeros 25 aa / 25) x 100
```

Si es mayor a 30 % es una posible proteína de membrana o señal; sin embargo, si es menor o igual, tiene menor proporción hidrofóbica N-terminal.

**Análisis 3: carga neta.** Cuenta los aminoácidos positivos (K, R, H) y los negativos (D, E) [4,5,6]:

```
carga neta = total(K, R, H) - total(D, E)
carga neta (%) = (carga neta / total de aminoácidos) x 100
```

Si la carga neta es positiva hay un sesgo catiónico que indica una posible afinidad por ácidos nucleicos; si es negativa, hay un sesgo aniónico que indica mayor solubilidad; si es cero, hay un balance neutro.

### Script 2: proteospy.sh

No recibe argumentos. Procesa todos los archivos `.faa` de la carpeta donde se ejecuta, así que hay que entrar primero a la carpeta con los archivos (TF_Grupo5):

```bash
cd TF_Grupo5
./proteospy.sh
```


Dentro del script se usa `ARCHIVOS=(./*.faa)` y se recorre con `for arch in "${ARCHIVOS[@]}"`.

Los datos de cada muestra (secuencias completas y 7-mers) se guardan en variables y arreglos de Bash (`SEQS_MUESTRA`, `COMPLETAS_MUESTRA`, `SIETEMERS_MUESTRA`), así que el script no crea archivos intermedios.

**Análisis 1: 7-mers exclusivos.** Con `awk` y un `for` se sacan todos los fragmentos de 7 aminoácidos de cada proteína, avanzando una posición cada vez. Con `sort -u` se quitan los repetidos. Luego se buscan los 7-mers que aparecen en más de una muestra (`sort` y `uniq -c`). Con `awk` se guardan esos repetidos en un arreglo (`rep[$0]=1`) y se dejan solo los 7-mers de la muestra que no están en ese arreglo (`!($0 in rep)`); los que quedan son exclusivos de la muestra:

```
% exclusividad = (7-mers exclusivos / 7-mers distintos de la muestra) x 100
```

**Análisis 2: proteínas completas compartidas.** Cada proteína se une en una sola línea. Con `sort` y `uniq -c` se cuenta en cuántas muestras aparece cada secuencia, y se seleccionan las que aparecen en todas:

```
% compartidas = (secuencias en todas las muestras / secuencias distintas del conjunto) x 100
```

**Análisis 3: proteínas completas exclusivas.** Con el mismo conteo, se seleccionan las secuencias que aparecen en una sola muestra y con `awk` se asignan a su muestra, dejando solo las secuencias de la muestra que están en esa lista:

```
% exclusivas = (secuencias exclusivas de la muestra / secuencias distintas de la muestra) x 100
```

En los dos últimos análisis se compara la secuencia completa y exacta: si dos proteínas se diferencian en un solo aminoácido, se consideran distintas.

## Entrada

Archivos `.faa` guardados en la carpeta `TF_Grupo5/`:

- `E.coli_k-12_AA.faa`
- `E.coli_sakai_patogena_AA.faa`
- `E.coli_nissle_probiotica_AA.faa`

Un archivo `.faa` es un FASTA con las proteínas de un organismo. Cada proteína tiene:
- **Una línea de cabecera** que empieza con `>` e incluye el identificador, la descripción y el organismo.
- **Una o más líneas de secuencia** con los aminoácidos en código de una letra de la IUPAC. Los scripts unen estas líneas antes de analizar.

Ejemplo:

```
>AAC73112.1 thr operon leader peptide [Escherichia coli str. K-12 substr. MG1655]
MKRISTTITTTITITTGNGAG
```

Como es mencionado al inicio, .faa contiene el producto final de la expresión génica (las proteínas), por eso sirve para calcular propiedades como la carga neta.

## Salida

**Script 1** crea el archivo `reporte_proteosnitch.txt` en la carpeta donde se ejecuta y lo muestra en pantalla. Tiene las métricas iniciales (número de proteínas y de aminoácidos) y el resultado y diagnóstico de los tres análisis.

**Script 2** crea solo el archivo `reporte_proteospy.txt` en la carpeta donde se ejecuta y lo muestra en pantalla. Tiene las métricas iniciales (número de archivos, de proteínas y de aminoácidos) y el resultado de los tres análisis. No crea archivos intermedios: los datos se guardan en variables y arreglos mientras corre el script.

## Estructura

```
TF_Grupo5/
├── README.md
├── proteosnitch.sh
├── proteospy.sh
├── E.coli_k-12_AA.faa
├── E.coli_sakai_(patogena)_AA.faa
└── E.coli_nissle_(probiotica)_AA.faa
```

## Ejemplo de ejecución

### Script 1

```bash
bash proteosnitch.sh E.coli_k-12_AA.faa
```

```
Métricas iniciales
Archivo analizado : datos/E.coli_k-12_AA.faa
Total proteinas   : 4300
Total aminoacidos : 1330036

ESTABILIDAD Y CISTEÍNAS
Cisteinas totales : 15470 (1% del proteoma)
Diagnostico       : <= 1% -> Ambiente intracelular

DESTINO N-TERMINAL
Proteina evaluada : >AAC73112.1 thr operon leader peptide [Escherichia coli ...]
Residuos L,I,V    : 6 / 25 (24%)
Diagnostico       : <= 30% -> Menor proporcion hidrofobica N-terminal

Balance electrostático
Positivos (K,R,H) : 162347 | Negativos (D,E): 145105
Carga neta        : 17242 (1%)
Diagnostico       : Sesgo cationico (+) -> Posible afinidad a acidos nucleicos
```
**Interpretación.**
- **Análisis 1:** las 15470 cisteínas son el 1.16 % de los 1330036 aminoácidos (el script muestra 1 % porque trunca los decimales). Está por debajo de 1.5 %, lo que corresponde a un ambiente intracelular reductor, normal en un proteoma con muchas proteínas citoplasmáticas.
- **Análisis 2:** 6 de los 25 primeros aminoácidos son L, I o V (24 %). Es menor a 30 %, así que tiene menor proporción hidrofóbica N-terminal.
- **Importante:** este análisis evalúa solo los primeros 25 aminoácidos del archivo, que son de la primera proteína (el péptido líder *thr*, de 21 aminoácidos, más 4 residuos de la siguiente). No clasifica todo el proteoma, así que no sirve para concluir dónde están localizadas todas las proteínas. Sería ideal poder realizar este análisis con cada proteína de los proteomas, sin embargo, llevaría más tiempo. 
- **Análisis 3:** hay más aminoácidos positivos (162347) que negativos (145105). La carga neta es de +17242 residuos (≈ 1.30 % del proteoma), es decir, un ligero sesgo catiónico, compatible con proteínas que se unen a ácidos nucleicos y ribosomas. La histidina está solo parcialmente cargada a pH neutro, así que contarla como positiva sobrestima un poco la carga.

### Script 2

```bash
cd TF_Grupo5
./proteospy.sh
```

Ejemplo con los tres proteomas de *E. coli* (K-12, Nissle y Sakai):

```
Archivos analizados : 3
Usuario / Fecha     : usuario | 2026-11-29 15:57:41
Total proteinas     : 14274
Total aminoacidos   : 4405313

ANÁLISIS 1: 7-MERS EXCLUSIVOS POR MUESTRA
Muestra: E.coli_k-12_AA | Distintos: 1267447 | Exclusivos: 113951 (8%)
Muestra: E.coli_nissle_probiotica_AA | Distintos: 1360963 | Exclusivos: 269324 (19%)
Muestra: E.coli_sakai_patogena_AA | Distintos: 1443624 | Exclusivos: 304598 (21%)

ANÁLISIS 2: PROTEÍNAS COMPLETAS COMPARTIDAS
Presentes en todas (3 muestras): 630 / 11729 secuencias distintas (5%)

ANÁLISIS 3: PROTEÍNAS COMPLETAS EXCLUSIVAS
Muestra: E.coli_k-12_AA | Distintas: 4259 | Exclusivas: 2872 (67%)
Muestra: E.coli_nissle_probiotica_AA | Distintas: 4633 | Exclusivas: 3617 (78%)
Muestra: E.coli_sakai_patogena_AA | Distintas: 5011 | Exclusivas: 3696 (73%)
```

**Interpretación.**
- **Análisis 1:** K-12 tiene la menor proporción de 7-mers exclusivos (8 %). Nissle (19 %) y Sakai (21 %) tienen más fragmentos que no aparecen en las otras dos cepas.
- **Análisis 2:** solo 630 de las 11729 secuencias distintas (5 %) son idénticas en las tres cepas.
- **Análisis 3:** entre el 67 % y el 78 % de las secuencias de cada cepa no aparecen en las otras dos.
  
**Importante:** en los análisis 2 y 3 se compara la secuencia completa y exacta. Un solo aminoácido distinto, o un inicio de proteína anotado de forma diferente, hace que la secuencia cuente como distinta. Por eso estos porcentajes no significan que las cepas tengan pocas proteínas parecidas, solo que pocas son idénticas.


## Control de errores

**proteosnitch.sh** termina con `exit 1` y un mensaje si:
- no se indica el archivo,
- el archivo no existe (`-f`),
- el archivo está vacío (`-s`).

**proteospy.sh** termina con `exit 1` y un mensaje si:
- no hay archivos `.faa` en la carpeta,
- un archivo está vacío (`-s`) o no se puede leer (`-r`),
- hay menos de dos archivos.

Además, antes de dividir para sacar un porcentaje se revisa que el total sea mayor que 0. En el Script 2 se usa `|| true` con `grep -c`, porque devuelve código 1 cuando cuenta 0 líneas, y se revisa con `-n` que las listas de 7-mers repetidos o de secuencias exclusivas no estén vacías antes de filtrar con `awk`.

## Limitaciones

- Los resultados son aproximaciones con la secuencia primaria. No reemplazan a SignalP [3] ni a experimentos.
- Bash solo calcula con enteros, así que los porcentajes se truncan (1.16 % se muestra como 1 %).
- El análisis 2 del Script 1 usa solo los primeros 25 aminoácidos del archivo, es decir, la primera proteína, y no todo el proteoma.
- La histidina (H) está solo parcialmente cargada a pH neutro, así que contarla como positiva sobrestima un poco la carga neta.
- El Script 2 debe ejecutarse dentro de la carpeta con los archivos `.faa`.
- El Script 2 guarda todos los datos en memoria (variables y arreglos de Bash), así que con proteomas mucho más grandes podría necesitar más memoria y tiempo.

## Código de los scripts

A continuación se incluye el código completo de los dos scripts.

### proteosnitch.sh

```bash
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
PCT_C=$(( (TOTAL_C * 100) / TOTAL_AA ))

if [ "$PCT_C" -gt 1 ]
then
    DIAG_CYS="> 1.5% -> Posibles puentes disulfuro y proteccion a estres"
else
    DIAG_CYS="<= 1.5% -> Ambiente intracelular"
fi



#------------------------------------------------------------------
# Análisis 2: Destino N-Terminal (Aminoácidos Hidrofóbicos L. I, V)
#------------------------------------------------------------------
# Objetivo: Evaluar potenciales proteínas de membrana

CAB_PRIMERA=$(grep "^>" "$ARCHIVO" | head -n 1)
NTERM="${SEQ_TOTAL:0:25}"
LARGO_NTERM=${#NTERM}
TOTAL_LIV=$(echo -n "$NTERM" | grep -o "[LIV]" | wc -l)
PCT_LIV=$(( (TOTAL_LIV * 100) / LARGO_NTERM ))

if [ "$PCT_LIV" -gt 30 ]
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
CARGA_PCT=$(( (DIF_CARGA * 100) / TOTAL_AA ))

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

Proteina evaluada : $CAB_PRIMERA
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
```

### proteospy.sh

```bash
#!/bin/bash
# proteospy.sh
# Autores: Macarena Muñoz y Adriano Gomez
# Uso: bash proteospy.sh (ejecutar dentro de la carpeta con archivos .faa)

#-----------------------------------------------------------
# Validación de archivos de entrada y métricas iniciales
#-----------------------------------------------------------

FECHA=$(date +"%Y-%m-%d %H:%M:%S")
USUARIO=$(whoami)
REPORTE="reporte_proteospy.txt"

ARCHIVOS=(./*.faa)
NUM_MUESTRAS=0
MUESTRAS=()

for arch in "${ARCHIVOS[@]}"
do
    if [ ! -f "$arch" ]
    then
        echo "Error: No se encontraron archivos .faa en la carpeta actual."
        exit 1
    elif [ ! -s "$arch" ]
    then
        echo "Error: El archivo '$arch' esta vacio."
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
SEQS_MUESTRA=()
COMPLETAS_MUESTRA=()

for muestra in "${MUESTRAS[@]}"
do
    arch="./$muestra.faa"

    # Unir cada proteína en una sola línea en mayúsculas y quitar asterisco final
    seqs=$(tr -d '\r' < "$arch" | awk '
        /^>/ { if (seq != "") print seq; seq = ""; next }
        { seq = seq $0 }
        END { if (seq != "") print seq }
    ' | tr 'a-z' 'A-Z' | sed 's/\*$//')

    n_prot=$(printf "%s\n" "$seqs" | grep -c ".")
    n_aa=$(printf "%s" "$seqs" | tr -d '\n' | wc -c)
    TOTAL_PROT=$((TOTAL_PROT + n_prot))
    TOTAL_AA=$((TOTAL_AA + n_aa))

    SEQS_MUESTRA+=("$seqs")
    COMPLETAS_MUESTRA+=("$(printf "%s\n" "$seqs" | sort -u)")
done

#-----------------------------------------------------------
# Análisis 1: Fragmentos exclusivos de siete aminoácidos
#-----------------------------------------------------------
# Objetivo: Extraer 7-mers únicos por muestra y contar los exclusivos

SIETEMERS_MUESTRA=()
TODOS_7MERS=""

for i in "${!MUESTRAS[@]}"
do
    sietemers=$(printf "%s\n" "${SEQS_MUESTRA[$i]}" | awk '
        {
            largo = length($0)
            for (pos = 1; pos <= largo - 6; pos++) {
                print substr($0, pos, 7)
            }
        }
    ' | sort -u)

    SIETEMERS_MUESTRA+=("$sietemers")
    TODOS_7MERS+="$sietemers"$'\n'
done

REPETIDOS_7MERS=$(printf "%s" "$TODOS_7MERS" | grep -v "^$" | sort | uniq -c | awk '$1 > 1 {print $2}')

EXCLUSIVOS_7MERS=()
for i in "${!MUESTRAS[@]}"
do
    if [ -n "$REPETIDOS_7MERS" ]
    then
        exc=$(printf "%s\n" "${SIETEMERS_MUESTRA[$i]}" | awk 'NR==FNR {rep[$0]=1; next} !($0 in rep)' <(printf "%s\n" "$REPETIDOS_7MERS") -)
    else
        exc="${SIETEMERS_MUESTRA[$i]}"
    fi
    EXCLUSIVOS_7MERS+=("$exc")
done

#-----------------------------------------------------------
# Análisis 2: Secuencias proteicas completas compartidas
#-----------------------------------------------------------
# Objetivo: Identificar proteínas completas idénticas presentes en todos los proteomas

TODAS_COMPLETAS=""
for i in "${!MUESTRAS[@]}"
do
    TODAS_COMPLETAS+="${COMPLETAS_MUESTRA[$i]}"$'\n'
done

CONTEO_COMPLETAS=$(printf "%s" "$TODAS_COMPLETAS" | grep -v "^$" | sort | uniq -c)
COMPARTIDAS_TODAS=$(printf "%s\n" "$CONTEO_COMPLETAS" | awk -v n="$NUM_MUESTRAS" '$1 == n {print $2}')

tot_comp=$(printf "%s\n" "$CONTEO_COMPLETAS" | grep -c "." || true)
n_comp=0
if [ -n "$COMPARTIDAS_TODAS" ]
then
    n_comp=$(printf "%s\n" "$COMPARTIDAS_TODAS" | grep -c ".")
fi

pct_comp=0
if [ "$tot_comp" -gt 0 ]
then
    pct_comp=$(( (n_comp * 100) / tot_comp ))
fi

#-----------------------------------------------------------
# Análisis 3: Secuencias proteicas completas exclusivas
#-----------------------------------------------------------
# Objetivo: Identificar proteínas completas idénticas presentes en un solo proteoma

EXCLUSIVAS_GLOBAL=$(printf "%s\n" "$CONTEO_COMPLETAS" | awk '$1 == 1 {print $2}')

EXCLUSIVAS_COMPLETAS=()
for i in "${!MUESTRAS[@]}"
do
    if [ -n "$EXCLUSIVAS_GLOBAL" ]
    then
        exc_m=$(printf "%s\n" "${COMPLETAS_MUESTRA[$i]}" | awk 'NR==FNR {uni[$0]=1; next} ($0 in uni)' <(printf "%s\n" "$EXCLUSIVAS_GLOBAL") -)
    else
        exc_m=""
    fi
    EXCLUSIVAS_COMPLETAS+=("$exc_m")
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

for i in "${!MUESTRAS[@]}"
do
    muestra="${MUESTRAS[$i]}"
    tot_7=$(printf "%s\n" "${SIETEMERS_MUESTRA[$i]}" | grep -c "." || true)
    exc_7=$(printf "%s\n" "${EXCLUSIVOS_7MERS[$i]}" | grep -c "." || true)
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

Presentes en todas ($NUM_MUESTRAS muestras): $n_comp / $tot_comp secuencias distintas ($pct_comp%)


==============================================
  ANÁLISIS 3: PROTEÍNAS COMPLETAS EXCLUSIVAS
==============================================
EOF

for i in "${!MUESTRAS[@]}"
do
    muestra="${MUESTRAS[$i]}"
    tot_m=$(printf "%s\n" "${COMPLETAS_MUESTRA[$i]}" | grep -c "." || true)
    exc_m=$(printf "%s\n" "${EXCLUSIVAS_COMPLETAS[$i]}" | grep -c "." || true)
    pct_m=0
    if [ "$tot_m" -gt 0 ]
    then
        pct_m=$(( (exc_m * 100) / tot_m ))
    fi
    echo "Muestra: $muestra | Distintas: $tot_m | Exclusivas: $exc_m ($pct_m%)" >> "$REPORTE"
done

echo "========================================================================================================================" >> "$REPORTE"

cat "$REPORTE"
```

## Referencias

1. Grimsley GR, Pace CN, Jurtshuk P Jr. On the mechanism of salt-induced conformational stability of ribonuclease T1 and ribonuclease A. Biochemistry. 1988;27(9):3242-3246. doi:10.1021/bi00409a017
2. Petersen, T. N., Brunak, S., von Heijne, G., & Nielsen, H. (2011). SignalP 4.0: discriminating signal peptides from transmembrane regions. Nature Methods, 8(10), 785–787. https://doi.org/10.1038/nmeth.1701
3. Requião RD, Fernandes L, de Souza HJA, Rossetto S, Domitrovic T, Palhano FL. Protein charge distribution in proteomes and its impact on translation. PLOS Comput Biol. 2017;13(5):e1005549. DOI: 10.1371/journal.pcbi.1005549
4. Xu Y, Wang H, Nussinov R, Ma B. Protein charge and mass contribute to the spatio-temporal dynamics of protein–protein interactions in a minimal proteome. Proteomics. 2013;13(8):1339–51. DOI: 10.1002/pmic.201100540
5. Uchikoga N, Takahashi S, Ke R, Sonoyama M, Mitaku S. Electric charge balance mechanism of extended soluble proteins. Protein Sci. 2005;14(1):74–80. DOI: 10.1110/ps.04984505
6. Mouratidis I, Chan CSY, Chantzi N, Tsiatsianis GC, Hemberg M, Ahituv N, et al. Quasi-prime peptides: identification of the shortest peptide sequences unique to a species. NAR Genom Bioinform. 2023;5(2):lqad039. doi: 10.1093/nargab/lqad039.
7. Jachmann C, Sun Z, Velghe K, Arsène-Ploetze F, Hirschler A, Zuallaert J, et al. The Escherichia coli PeptideAtlas build: characterizing the observed Escherichia coli pan-proteome and its post-translational modifications. J Proteome Res. 2026;25(2):1027-41. doi: 10.1021/acs.jproteome.5c00902.

## Autores

- Macarena Muñoz
- Adriano Gomez
