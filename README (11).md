<div align="center">

# TF_Grupo5 · ProteoSnitch y ProteoSpy

**Perfilado biofísico y comparación de proteomas de *Escherichia coli* en GNU Bash**

Formato asignado: FASTA de aminoácidos (`.faa`)

Principios de Programación Bioinformática (1ABL0053) · UPC · Semestre 2026-2

</div>

---

Dos scripts en Bash que analizan proteomas en formato `.faa`: **`proteosnitch.sh`** perfila un proteoma (cisteínas, hidrofobicidad N-terminal y carga neta) y **`proteospy.sh`** compara varios proteomas (7-mers exclusivos y secuencias completas compartidas y exclusivas).

| Dato | Detalle |
|---|---|
| **Repositorio** | `TF_Grupo5` |
| **Asignatura** | Principios de Programación Bioinformática (1ABL0053) · Semestre 2026-2 |
| **Institución** | Universidad Peruana de Ciencias Aplicadas (UPC) · Facultad de Ciencias de la Salud · Carrera de Biología |
| **Docentes** | Dr. Frank Guzman / MSc. Manuel Ramirez |
| **Grupo** | Grupo 5 |

## Descripción

Los scripts extraen información biológica de proteomas completos sin alineamientos ni software especializado. Solo usan utilidades estándar de Unix (`awk`, `sed`, `grep`, `sort`, `uniq`, `wc`, `tr`), variables, arreglos, condicionales y bucles `for`. Sus análisis son completamente distintos entre sí.

| Script | Modalidad | Pregunta biológica |
|---|---|---|
| `proteosnitch.sh` | **Mono-muestra**: un archivo `.faa` | ¿Qué perfil de estabilidad estructural, hidrofobicidad N-terminal y balance electrostático tiene un proteoma? |
| `proteospy.sh` | **Lote y comparativo**: dos o más `.faa` | ¿Qué fragmentos y proteínas completas distinguen a unas cepas de otras y cuáles comparten todas? |

**Justificación biológica.** Se trabaja con tres aislados de *E. coli* de estilos de vida contrastantes [1,2]. El proteoma es el producto final de la expresión génica y, a partir de su secuencia primaria, pueden formularse hipótesis sobre el entorno redox (cisteínas), la localización (hidrofobicidad N-terminal) y la interacción con otras moléculas (carga neta). Las cepas de *E. coli* comparten un genoma núcleo y difieren en un genoma accesorio muy variable, por lo que la especie se describe mejor mediante su pangenoma [3,4]. `proteospy.sh` aproxima esta idea a nivel proteico con criterios de **identidad exacta**: fragmentos de siete aminoácidos exclusivos de una cepa (enfoque relacionado con los péptidos *quasi-prime* [5]) y proteínas completas idénticas compartidas por todas las cepas o exclusivas de una.

**Justificación computacional.** Bash y las utilidades POSIX existen en cualquier Linux, procesan los proteomas (~1,3 millones de residuos) como flujos de texto y comparan cepas por coincidencia exacta de cadenas (`sort -u`, `uniq -c`, `grep -F -x`) de forma rápida y reproducible. No hay rutas fijas: `proteosnitch.sh` recibe el archivo como argumento y `proteospy.sh` trabaja sobre los `.faa` de la carpeta donde se ejecuta.

## Requisitos

| Requisito | Detalle |
|---|---|
| Sistema operativo | Linux o entorno POSIX (Ubuntu/Debian, WSL2 en Windows, Google Cloud Shell) |
| GNU Bash | 4.3 o superior (arreglos y subcadenas `${variable:inicio:largo}`) [7,8] |
| Utilidades | `awk`, `sed`, `grep`, `sort`, `uniq`, `wc`, `tr`, `head`, `basename`, `date`, `whoami`, `mkdir`, `cat` |

No se necesitan bibliotecas ni paquetes adicionales. Para verificar el entorno y la sintaxis de los scripts:

```bash
bash --version | head -n 1
bash -n proteosnitch.sh && bash -n proteospy.sh && echo "Sintaxis correcta"
```

> [!NOTE]
> Si los archivos se editaron en Windows y tienen saltos de línea `CRLF`, conviértalos con `dos2unix archivo.faa`. `proteospy.sh` ya elimina los `\r` automáticamente.

## Uso

**Inicio rápido**, desde la carpeta `TF_Grupo5/`:

```bash
chmod +x proteosnitch.sh proteospy.sh              # opcional
bash proteosnitch.sh datos/E.coli_k-12_AA.faa      # Script 1: un proteoma
cd datos && bash ../proteospy.sh                   # Script 2: los tres proteomas
```

### Script 1 · `proteosnitch.sh`

```bash
bash proteosnitch.sh <archivo.faa>
```

| Argumento | Descripción |
|---|---|
| `<archivo.faa>` | Un único proteoma en formato FASTA de aminoácidos. Debe existir y no estar vacío. |

```mermaid
flowchart TD
    A["bash proteosnitch.sh archivo.faa"] --> B{"¿Existe, es archivo<br/>y no está vacío?"}
    B -- No --> E["Mensaje de error<br/>y exit 1"]
    B -- Sí --> C["Métricas iniciales:<br/>proteínas y aminoácidos"]
    C --> D1["Análisis 1<br/>% cisteínas"]
    C --> D2["Análisis 2<br/>% L, I, V en 25 aa N-terminales"]
    C --> D3["Análisis 3<br/>carga neta K,R,H vs D,E"]
    D1 --> F["reporte_proteoseeker.txt<br/>y salida en consola"]
    D2 --> F
    D3 --> F
```

Para las métricas iniciales, `grep -c "^>"` cuenta las proteínas. Para el total de aminoácidos se descartan las cabeceras (`grep -v "^>"`), se unen las líneas (`tr -d '\n'`), se pasa a mayúsculas (`tr 'a-z' 'A-Z'`) y se mide la longitud con `${#SEQ_TOTAL}`.

#### Análisis 1 · Estabilidad estructural por cisteínas

```text
% C = (Total de C / Total de aminoácidos) × 100
```

Las cisteínas se cuentan con `grep -o "C" | wc -l` y el resultado se contrasta con el umbral de **1,5 %**:

| Resultado | Diagnóstico impreso | Interpretación biológica |
|---|---|---|
| Bajo el umbral | `<= 1.5% -> Ambiente intracelular` | Predominio de ambientes reductores (citoplasma), con cisteínas como tioles libres. |
| Sobre el umbral | `> 1.5% -> Posibles puentes disulfuro y proteccion a estres` | Proteínas expuestas a estrés oxidativo o a ambientes extracelulares. |

> [!NOTE]
> El cálculo usa aritmética entera de Bash (`$(( ))`): el porcentaje se trunca y la comparación es `-gt 1`, por lo que el diagnóstico «> 1.5 %» se activa desde un 2 % truncado (ver [Limitaciones](#limitaciones-biológicas-y-computacionales)).

#### Análisis 2 · Hidrofobicidad N-terminal (lógica tipo SignalP)

Con `${SEQ_TOTAL:0:25}` se aíslan los primeros 25 residuos, se cuentan los aminoácidos alifáticos hidrofóbicos **L, I, V** (`grep -o "[LIV]" | wc -l`) y se calcula su porcentaje:

```text
% N-terminal hidrofóbico = (L + I + V en la ventana / largo de la ventana) × 100
```

| Resultado | Diagnóstico impreso | Interpretación biológica |
|---|---|---|
| > 30 % | `Potencial proteina de membrana / senal` | Posible péptido señal bacteriano o segmento transmembrana inicial. |
| ≤ 30 % | `Menor proporcion hidrofobica N-terminal` | Perfil compatible con una proteína intracelular. |

Los péptidos señal presentan un núcleo hidrofóbico N-terminal que permite el reconocimiento por la maquinaria de translocación [9,10]. El reporte indica la cabecera de la proteína evaluada.

> [!WARNING]
> La ventana se toma de la secuencia concatenada del archivo, por lo que corresponde al inicio de la **primera proteína** del `.faa` (ver [Limitaciones](#limitaciones-biológicas-y-computacionales)).

#### Análisis 3 · Balance electrostático y carga neta global

Compara los residuos básicos (**K, R, H**) con los ácidos (**D, E**), contados con `grep -o "[KRH]"` y `grep -o "[DE]"`:

```text
Carga neta     = Total(K, R, H) − Total(D, E)
Carga neta (%) = (Carga neta / Total de aminoácidos) × 100
```

| Resultado | Diagnóstico impreso | Interpretación biológica |
|---|---|---|
| Carga neta > 0 | `Sesgo cationico (+) -> Posible afinidad a acidos nucleicos` | Afinidad por ADN/ARN y ribosomas, de carga negativa [11,12]. |
| Carga neta < 0 | `Sesgo anionico (-) -> Mayor solubilidad en medio acuoso y repulsion frente a moleculas negativas` | Solubilidad coloidal en el citoplasma [11,13]. |
| Carga neta = 0 | `Balance neutro (0)` | Equilibrio electrostático. |

---

### Script 2 · `proteospy.sh`

```bash
cd <carpeta_con_archivos_faa>
bash <ruta_a>/proteospy.sh
```

No recibe argumentos: procesa en un bucle todos los `*.faa` de la carpeta actual y crea allí `resultados_proteobarcode/`. Requiere **al menos dos** archivos.

```mermaid
flowchart TD
    A["cd datos && bash ../proteospy.sh"] --> B["Validar cada .faa:<br/>existe, no vacío, legible"]
    B --> C{"¿Hay 2 o más<br/>archivos?"}
    C -- No --> E["Mensaje de error<br/>y exit 1"]
    C -- Sí --> D["Bucle por muestra:<br/>una proteína por línea,<br/>secuencias únicas y 7-mers únicos"]
    D --> F1["Análisis 1<br/>7-mers exclusivos"]
    D --> F2["Análisis 2<br/>secuencias completas compartidas"]
    D --> F3["Análisis 3<br/>secuencias completas exclusivas"]
    F1 --> G["reporte_proteospy.txt<br/>y salida en consola"]
    F2 --> G
    F3 --> G
```

**Nombres con paréntesis y espacios.** Los archivos de entrada incluyen paréntesis, como `E.coli_sakai_(patogena)_AA.faa`. En Bash son metacaracteres: sin protección provocan `syntax error near unexpected token '('`. En la terminal se entrecomillan (o se escapan):

```bash
ls -l "datos/E.coli_sakai_(patogena)_AA.faa"
ls -l 'datos/E.coli_nissle_(probiotica)_AA.faa'
ls -l datos/E.coli_sakai_\(patogena\)_AA.faa
```

Dentro del script, los archivos se capturan con el comodín `./*.faa` en un arreglo y **todas las expansiones van entre comillas**, lo que evita la división de palabras:

```bash
ARCHIVOS=(./*.faa)
for arch in "${ARCHIVOS[@]}"
do
    nombre=$(basename "$arch" .faa)
    ...
done
```

Así, el usuario **no escribe** esos nombres: basta ejecutar el script dentro de `datos/`. En el reporte, cada muestra aparece con el nombre del archivo sin la extensión.

**Preparación por muestra.** El script elimina `\r` (`tr -d '\r'`), une con `awk` cada proteína en **una sola línea**, pasa a mayúsculas, quita el asterisco final (`sed 's/\*$//'`), cuenta proteínas y aminoácidos, y genera la lista de secuencias completas únicas y la de 7-mers únicos (`sort -u`).

#### Análisis 1 · Fragmentos exclusivos de siete aminoácidos (7-mers)

1. `awk` recorre cada proteína con una ventana deslizante `for (i = 1; i <= largo - 6; i++) print substr($0, i, 7)`. Como cada proteína ocupa una línea, **nunca se mezclan secuencias distintas**.
2. `LC_ALL=C sort -u` deja los 7-mers distintos de cada muestra.
3. Con `sort | uniq -c` se seleccionan los 7-mers presentes en **más de una** muestra (`7mers_repetidos.txt`).
4. Para cada muestra, `grep -F -x -v -f 7mers_repetidos.txt <muestra>.7mers_unicos.txt` aplica una diferencia exacta de conjuntos (`-F` texto literal, `-x` línea completa, `-v` invertir) y deja los 7-mers presentes **solo** en esa muestra.

```text
% exclusividad = (7-mers exclusivos / 7-mers distintos de la muestra) × 100
```

Es una huella molecular por fragmentos cortos, relacionada con los péptidos *quasi-prime* [5].

#### Análisis 2 · Secuencias proteicas completas compartidas

1. `sort | uniq -c` sobre las secuencias completas únicas de todas las muestras genera `conteo_completas.txt`: cada secuencia precedida del número de muestras en que aparece.
2. `awk -v n="$NUM_MUESTRAS" '$1 == n {print $2}'` selecciona las presentes en **todas** las muestras (`compartidas_todas.txt`).

```text
% compartidas = (presentes en todas las muestras / distintas del conjunto) × 100
```

El criterio es de **identidad exacta**. Se inspira en el genoma núcleo (*core genome*) de los estudios pangenómicos [4], pero sin agrupar genes homólogos: una proteína con un solo aminoácido distinto no cuenta como compartida.

#### Análisis 3 · Secuencias proteicas completas exclusivas

1. De `conteo_completas.txt`, `awk '$1 == 1 {print $2}'` extrae las secuencias que aparecen en una sola muestra (`exclusivas_global.txt`).
2. En un bucle por muestra, `grep -F -x -f exclusivas_global.txt <muestra>.completas.txt` asigna cada una a su muestra de origen.

```text
% exclusivas = (exclusivas de la muestra / distintas de la muestra) × 100
```

A diferencia del Análisis 1, compara la proteína completa y puede reflejar mutaciones, variación intraespecífica o genes adquiridos horizontalmente. Una secuencia exclusiva no implica ausencia de homólogos en las demás cepas.

## Entrada

Archivos `.faa` organizados en la carpeta `datos/`. `proteosnitch.sh` recibe **uno**; `proteospy.sh` procesa **todos** los de la carpeta (mínimo dos).

| Cepa | Categoría | Perfil clínico / aplicación | Archivo |
|---|---|---|---|
| **K-12** (MG1655) | Comensal de referencia de laboratorio | Clonación, expresión génica y genética básica; no patógena | `E.coli_k-12_AA.faa` |
| **Sakai** (STEC O157:H7) | Patógena enterohemorrágica (EHEC) | Colitis hemorrágica, toxina Shiga y síndrome urémico hemolítico | `E.coli_sakai_(patogena)_AA.faa` |
| **Nissle 1917** (O6:K5:H1) | Probiótica intestinal | Exclusión competitiva de patógenos; interacción con la microbiota | `E.coli_nissle_(probiotica)_AA.faa` |

### El formato `.faa`

El formato FASTA [6] es de texto plano. La variante `.faa` contiene las **secuencias de aminoácidos de las proteínas traducidas** de un genoma anotado. Cada registro tiene:

1. **Línea de cabecera:** comienza con `>` e incluye un identificador único, normalmente un número de accesión de una base de datos curada, y metadatos descriptivos (anotación funcional y organismo).
2. **Líneas de secuencia:** la cadena de residuos, que suele partirse en líneas de longitud fija; **una proteína puede ocupar varias líneas** y los scripts las unen antes de analizarlas.

```fasta
>AAC73112.1 thr operon leader peptide [Escherichia coli str. K-12 substr. MG1655]
MKRISTTITTTITITTGNGAG
```

**Alfabeto.** Código IUPAC de una letra para los 20 aminoácidos proteinogénicos: `A` `R` `N` `D` `C` `Q` `E` `G` `H` `I` `L` `K` `M` `F` `P` `S` `T` `W` `Y` `V`. También pueden aparecer `X` (indeterminado), `B`/`Z` (ambigüedades), `U` (selenocisteína), `O` (pirrolisina) y `*` (codón de parada, que `proteospy.sh` elimina del extremo final).

**Relevancia funcional.** A diferencia de los formatos de nucleótidos (`.fna`, `.ffn`), el `.faa` representa el **producto final de la expresión génica**: las proteínas que realizan la actividad catalítica, estructural y de transporte de la célula. Es la entrada natural para BLASTp, búsqueda de dominios, predicción de péptidos señal, localización subcelular y cálculos biofísicos (carga neta, peso molecular, punto isoeléctrico). Además, su alfabeto de 20 símbolos revela diferencias que los nucleótidos ocultan, como las mutaciones sinónimas.

## Salida

### `proteosnitch.sh`

| Archivo / carpeta | Contenido |
|---|---|
| `reporte_proteoseeker.txt` | Reporte con las métricas iniciales y el diagnóstico de los tres análisis. Se escribe en el directorio actual y se imprime también en consola. |
| `resultados_proteosnitch/` | Carpeta creada con `mkdir -p` al iniciar el script. |

### `proteospy.sh` (carpeta `resultados_proteobarcode/`)

| Archivo | Contenido |
|---|---|
| `reporte_proteospy.txt` | Reporte con las métricas iniciales y los tres análisis. Se imprime también en consola. |
| `<muestra>.completas.txt` | Secuencias completas **distintas** de la muestra, una por línea. |
| `<muestra>.7mers_unicos.txt` | 7-mers distintos de la muestra. |
| `<muestra>.7mers_exclusivos.txt` | 7-mers presentes solo en esa muestra. |
| `7mers_repetidos.txt` | 7-mers presentes en dos o más muestras. |
| `conteo_completas.txt` | Salida de `uniq -c`: número de muestras en que aparece cada secuencia completa, seguido de la secuencia. |
| `compartidas_todas.txt` | Secuencias completas presentes en todas las muestras. |
| `exclusivas_global.txt` | Secuencias completas que aparecen en una sola muestra. |
| `<muestra>.completas_exclusivas.txt` | Secuencias completas exclusivas de cada muestra. |

Los intermedios se conservan para poder auditar cada paso; solo se borran los temporales `<muestra>.seqs.tmp`. Al ser todos `.txt`, una nueva ejecución no los confunde con archivos de entrada.

## Estructura

```text
TF_Grupo5/
├── README.md
├── proteosnitch.sh                       # Script 1: análisis mono-muestra
├── proteospy.sh                          # Script 2: comparativa en lote
└── datos/
    ├── E.coli_k-12_AA.faa
    ├── E.coli_sakai_(patogena)_AA.faa
    └── E.coli_nissle_(probiotica)_AA.faa
```

Archivos generados al ejecutar los scripts desde `TF_Grupo5/` (Script 1) y desde `datos/` (Script 2):

```text
TF_Grupo5/
├── reporte_proteoseeker.txt              # proteosnitch.sh
├── resultados_proteosnitch/              # proteosnitch.sh
└── datos/
    └── resultados_proteobarcode/         # proteospy.sh
        ├── reporte_proteospy.txt
        ├── <muestra>.completas.txt       # uno por muestra
        ├── <muestra>.7mers_unicos.txt
        ├── <muestra>.7mers_exclusivos.txt
        ├── <muestra>.completas_exclusivas.txt
        ├── 7mers_repetidos.txt
        ├── conteo_completas.txt
        ├── compartidas_todas.txt
        └── exclusivas_global.txt
```

## Ejemplo de ejecución

### `proteosnitch.sh` sobre el proteoma de *E. coli* K-12

```bash
bash proteosnitch.sh datos/E.coli_k-12_AA.faa
```

```text
========================================================================
              R          E          P          O          R          T          E
========================================================================

==========================================
            Métricas iniciales
==========================================

Archivo analizado : datos/E.coli_k-12_AA.faa
Usuario / Fecha   : usuario | 2026-11-29 02:11:35
Total proteinas   : 4300
Total aminoacidos : 1330036

==========================================
         ESTABILIDAD Y CISTEÍNAS
==========================================

Cisteinas totales : 15470 (1% del proteoma)
Diagnostico       : <= 1.5% -> Ambiente intracelular

==========================================
            DESTINO N-TERMINAL
==========================================

Proteina evaluada : >AAC73112.1 thr operon leader peptide [Escherichia coli ...]
Residuos L,I,V    : 6 / 25 (24%)
Diagnostico       : <= 30% -> Menor proporcion hidrofobica N-terminal

==========================================
          Balance electrostático
==========================================

Positivos (K,R,H) : 162347 | Negativos (D,E): 145105
Carga neta        : 17242 (1%)
Diagnostico       : Sesgo cationico (+) -> Posible afinidad a acidos nucleicos

========================================================================
```

> Las líneas decorativas y la cabecera de la proteína se acortaron para la visualización; el contenido es el que imprime el script.

**Interpretación.** Con un 1,16 % de cisteínas (15 470 de 1 330 036 residuos), K-12 queda bajo el umbral de 1,5 %, coherente con un proteoma dominado por proteínas citoplasmáticas en ambiente reductor. La carga neta es positiva (+17 242 residuos, ≈ 1,3 %): ligero sesgo catiónico, compatible con la abundancia de proteínas que interactúan con ácidos nucleicos y ribosomas.

### `proteospy.sh` sobre varios proteomas

```bash
cd datos
bash ../proteospy.sh
```

Ejecución con tres archivos de prueba (8 proteínas en total); con los proteomas completos de `datos/` el formato es idéntico y las cifras son mayores:

```text
========================================================================
              R          E          P          O          R          T          E
========================================================================

==============================================
              Métricas iniciales
==============================================

Archivos analizados : 3
Usuario / Fecha     : usuario | 2026-11-28 16:01:12
Total proteinas     : 8
Total aminoacidos   : 2199

==============================================
   ANÁLISIS 1: 7-MERS EXCLUSIVOS POR MUESTRA
==============================================
Muestra: DJO10A | Distintos: 589 | Exclusivos: 8 (1%)
Muestra: JCM1217 | Distintos: 589 | Exclusivos: 35 (5%)
Muestra: NCC2705 | Distintos: 973 | Exclusivos: 391 (40%)

==============================================
  ANÁLISIS 2: PROTEÍNAS COMPLETAS COMPARTIDAS
==============================================
Presentes en todas (3 muestras): 1 / 6 secuencias distintas (16%)

==============================================
  ANÁLISIS 3: PROTEÍNAS COMPLETAS EXCLUSIVAS
==============================================
Muestra: DJO10A | Distintas: 2 | Exclusivas: 1 (50%)
Muestra: JCM1217 | Distintas: 2 | Exclusivas: 1 (50%)
Muestra: NCC2705 | Distintas: 4 | Exclusivas: 3 (75%)

========================================================================
```

**Cómo leer los porcentajes** (truncados a enteros):

| Análisis | Valor alto | Valor bajo |
|---|---|---|
| 1 · 7-mers exclusivos | Mayor proporción de fragmentos ausentes en las demás muestras. | La mayoría de los fragmentos se comparte con otra muestra. |
| 2 · Completas compartidas | Mayor núcleo proteico idéntico en todas las muestras. | Pocas secuencias coinciden exactamente en todas. |
| 3 · Completas exclusivas | Mayor proporción de proteínas propias de la muestra. | La mayoría de sus secuencias también está en otras muestras. |

## Manejo de errores y robustez

### `proteosnitch.sh`

| Condición | Comportamiento |
|---|---|
| No se indica archivo (`$# -lt 1`) | `Error: Falta indicar el archivo .faa.` y `exit 1` |
| El archivo no existe (`! -f`) | `Error: El archivo '...' no existe.` y `exit 1` |
| El archivo está vacío (`! -s`) | `Error: El archivo '...' esta vacio.` y `exit 1` |

La cadena `if`/`elif` ejecuta solo el primer error detectado, y `ARCHIVO` va entre comillas en todas las pruebas, de modo que nombres con espacios o paréntesis no rompen el script.

### `proteospy.sh`

| Condición | Comportamiento |
|---|---|
| No hay `.faa` en la carpeta (`! -f`) | `Error: No se encontraron archivos .faa en la carpeta actual.` y `exit 1` |
| Archivo vacío (`! -s`) | `Error: El archivo '...' esta vacio.` y `exit 1` |
| Archivo no legible (`! -r`) | `Error: El archivo '...' no se puede leer.` y `exit 1` |
| Menos de dos archivos | `Error: Se necesitan al menos dos archivos .faa para comparar.` y `exit 1` |
| Denominador igual a 0 | Se comprueba `[ "$total" -gt 0 ]` antes de dividir; si no se cumple, el porcentaje queda en 0 |
| `grep` sin coincidencias | Se añade `\|\| true`, porque `grep` devuelve código 1 cuando no encuentra líneas, y eso no es un error del análisis |

Otras medidas: `tr -d '\r'` elimina los saltos de línea de Windows; `LC_ALL=C` fija el orden de `sort`, `uniq` y `grep` para que los resultados sean reproducibles en cualquier equipo; `mkdir -p` permite repetir la ejecución sin error; y todas las variables con rutas van entre comillas dobles.

## Limitaciones biológicas y computacionales

### Biológicas

* **Predicción basada en secuencia primaria.** Los diagnósticos son heurísticas de composición, no predicciones estructurales. La hidrofobicidad N-terminal no equivale a detectar un péptido señal: SignalP 4.0 y 5.0 [9,10] usan redes neuronales que reconocen la arquitectura completa (región N cargada, núcleo hidrofóbico y sitio de corte) y distinguen péptidos señal de segmentos transmembrana. El umbral del 30 % puede dar falsos positivos y negativos, y toda clasificación requiere validación experimental.
* **Umbral de cisteínas.** El 1,5 % es una referencia general. El conteo global no distingue cisteínas libres, unidas a metales o en puentes disulfuro, ni su ubicación.
* **Carga neta y pKa.** El balance K, R, H frente a D, E supone ionización completa a pH fisiológico neutro. La histidina (pKa de la cadena lateral ≈ 6) está solo parcialmente protonada a pH 7, por lo que contarla como positiva sobrestima la carga. Tampoco se consideran los extremos de la cadena, el microambiente ni las modificaciones post-traduccionales, y se evalúa la carga del proteoma completo, no la de cada proteína [11–13].
* **Exclusividad contextual.** Un 7-mer o una proteína son «exclusivos» solo respecto a **las muestras incluidas**; con tres cepas no demuestran exclusividad de toda la especie ni son biomarcadores validados [5]. Añadir o quitar una cepa cambia los resultados.
* **Identidad exacta.** Una sola sustitución convierte dos homólogas en secuencias «distintas»: el porcentaje de compartidas subestima la conservación funcional y el de exclusivas sobrestima la divergencia [4]. Los resultados reflejan diferencias de secuencia, no necesariamente funcionales.

### Computacionales y de implementación

**`proteosnitch.sh`**

* **Aritmética entera.** Bash no maneja decimales: los porcentajes se truncan (1,16 % se muestra como 1 %) y la prueba de cisteínas usa `-gt 1`, por lo que un proteoma con 1,5 % a 1,99 % se clasificaría como «<= 1.5%».
* **Análisis 2 sobre una sola ventana.** `${SEQ_TOTAL:0:25}` toma los 25 primeros residuos de la secuencia concatenada: evalúa la **primera proteína** del archivo y no clasifica todo el proteoma. Si esa proteína tiene menos de 25 residuos, la ventana incluye los primeros de la siguiente: en K-12, el péptido líder *thr* (21 aa) más 4 residuos de la proteína contigua, de ahí el `6 / 25` del ejemplo.
* **Sin protección ante un proteoma sin secuencias.** Un archivo no vacío sin residuos produciría una división por cero; no se verifica la presencia de cabeceras `>`.
* **Ubicación del reporte.** Se escribe en el directorio actual, no dentro de `resultados_proteosnitch/`.

**`proteospy.sh`**

* **Directorio de trabajo.** Procesa los `.faa` de la carpeta actual; debe ejecutarse dentro de `datos/` o de una copia con los archivos.
* **Origen de los 7-mers.** Las listas de 7-mers exclusivos no indican la proteína de la que provienen.
* **Rendimiento.** `sort -u` y `grep -F -x -v -f` con listas de ~10⁶ líneas son exactos pero consumen tiempo y memoria; para proteomas mucho mayores convendría usar tablas asociativas en `awk` o herramientas especializadas.
* **Archivos intermedios.** No se limpian automáticamente (se conservan a propósito para auditar) y una interrupción con `Ctrl+C` puede dejar archivos `.seqs.tmp`.
* **Porcentajes enteros.** Igual que en el Script 1, se truncan.

## Referencias bibliográficas

1. Blattner FR, Plunkett G 3rd, Bloch CA, Perna NT, Burland V, Riley M, et al. The complete genome sequence of *Escherichia coli* K-12. Science. 1997;277(5331):1453-62. doi:10.1126/science.277.5331.1453.
2. Hayashi T, Makino K, Ohnishi M, Kurokawa K, Ishii K, Yokoyama K, et al. Complete genome sequence of enterohemorrhagic *Escherichia coli* O157:H7 and genomic comparison with a laboratory strain K-12. DNA Res. 2001;8(1):11-22. doi:10.1093/dnares/8.1.11.
3. Rasko DA, Rosovitz MJ, Myers GSA, Mongodin EF, Fricke WF, Gajer P, et al. The pangenome structure of *Escherichia coli*: comparative genomic analysis of *E. coli* commensal and pathogenic isolates. J Bacteriol. 2008;190(20):6881-93. doi:10.1128/JB.00619-08.
4. Tettelin H, Masignani V, Cieslewicz MJ, Donati C, Medini D, Ward NL, et al. Genome analysis of multiple pathogenic isolates of *Streptococcus agalactiae*: implications for the microbial pan-genome. Proc Natl Acad Sci U S A. 2005;102(39):13950-5. doi:10.1073/pnas.0506758102.
5. Mouratidis I, Chan CSY, Chantzi N, Tsiatsianis GC, Hemberg M, Ahituv N, et al. Quasi-prime peptides: identification of the shortest peptide sequences unique to a species. NAR Genom Bioinform. 2023;5(2):lqad039. doi:10.1093/nargab/lqad039.
6. Pearson WR, Lipman DJ. Improved tools for biological sequence comparison. Proc Natl Acad Sci U S A. 1988;85(8):2444-8. doi:10.1073/pnas.85.8.2444.
7. Blum R, Bresnahan C. Linux command line and shell scripting bible. 4.ª ed. Hoboken: Wiley; 2021.
8. GNU Project. GNU Bash reference manual [Internet]. Boston: Free Software Foundation. [citado 29 nov 2026]. Disponible en: https://www.gnu.org/software/bash/manual/
9. Petersen TN, Brunak S, von Heijne G, Nielsen H. SignalP 4.0: discriminating signal peptides from transmembrane regions. Nat Methods. 2011;8(10):785-7. doi:10.1038/nmeth.1701.
10. Almagro Armenteros JJ, Tsirigos KD, Sønderby CK, Petersen TN, Winther O, Brunak S, et al. SignalP 5.0 improves signal peptide predictions using deep neural networks. Nat Biotechnol. 2019;37(4):420-3. doi:10.1038/s41587-019-0036-z.
11. Requião RD, Fernandes L, de Souza HJA, Rossetto S, Domitrovic T, Palhano FL. Protein charge distribution in proteomes and its impact on translation. PLoS Comput Biol. 2017;13(5):e1005549. doi:10.1371/journal.pcbi.1005549.
12. Xu Y, Wang H, Nussinov R, Ma B. Protein charge and mass contribute to the spatio-temporal dynamics of protein-protein interactions in a minimal proteome. Proteomics. 2013;13(8):1339-51. doi:10.1002/pmic.201100540.
13. Uchikoga N, Takahashi S, Ke R, Sonoyama M, Mitaku S. Electric charge balance mechanism of extended soluble proteins. Protein Sci. 2005;14(1):74-80. doi:10.1110/ps.04984505.

## Autor

| Integrante | Contribución |
|---|---|
| Macarena Muñoz | 100 % |
| Adriano Gomez | 100 % |

<div align="center">

*Trabajo Final · Principios de Programación Bioinformática (1ABL0053) · UPC · 2026-2 · Grupo 5*

</div>
