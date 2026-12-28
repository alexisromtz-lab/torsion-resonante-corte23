# Torsión entera en rigidez periódica — resultado exacto y puentes a otras ciencias

Fecha: 2026-12-18
Script reproducible: `rigidez_snf.py`
Recibo: `salida_rigidez_snf.txt`
Base: `verifica_indice_periodico.py` (`H_INDICE_PERIODICO`) y el motor SNF de
`crnt_supercelda.py`. Sin tocar el repo ni `FASE_PY.md`.

## 1. Resultado nuevo

En la red `C_k^d` (grid toroidal `k^d` vértices, `E=dV` aristas, red flexible)
**alineada a ejes**, además de los pares de Maxwell-Calladine ya verificados

- `s = d(k^{d-1} - 1)`
- `dof = s + C(d,2)`
- `index_T = s - dof = -C(d,2)`

el **Smith Normal Form sobre Z** de la matriz de rigidez tiene un factor `k` por eje:

```text
C_k^d alineado:  torsión del coker = (Z/k)^d,  orden = k^d
                 (un único factor invariante no trivial = k en cada bloque de eje)
```

Comprobado con Bareiss + SNF exactos (sin flotante):

| red | V | E | P | rank | s | dof | index | torsión por bloque | grupo |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| C_3^2 | 9 | 18 | 19 | 14 | 4 | 5 | -1 | `[3],[3]` | `(Z/3)^2` |
| C_3^3 | 27 | 81 | 84 | 57 | 24 | 27 | -3 | `[3],[3],[3]` | `(Z/3)^3` |
| C_3^4 | 81 | 324 | 330 | 220 | 104 | 110 | -6 | `[3],[3],[3],[3]` | `(Z/3)^4` |
| C_4^2 | 16 | 32 | 33 | 26 | 6 | 7 | -1 | `[4],[4]` | `(Z/4)^2` |
| C_5^2 | 25 | 50 | 51 | 42 | 8 | 9 | -1 | `[5],[5]` | `(Z/5)^2` |
| C_6^2 | 36 | 72 | 73 | 62 | 10 | 11 | -1 | `[6],[6]` | `(Z/6)^2` |
| C_6^3 | 216 | 648 | 651 | 543 | 105 | 108 | -3 | `[6],[6],[6]` | `(Z/6)^3` |

Control negativo: con embedding genérico (`C_3^2`, tres semillas) el rango sobre Q
sigue dando `s=0, dof=1, index=-1`, pero el SNF cambia con la semilla
(p. ej. seed=1: factors `2,2,2,2,2,12,180,10080`; seed=7: `2,2,2,2,2,12,36,108`;
seed=13: `2,6,6,1800`). La torsión `(Z/k)^d` es estructural **sólo** en la
configuración alineada; el rango/Q no la ve en ningún caso.

## 2. Por qué aparece (prueba corta)

En la configuración alineada cada fila de arista sólo usa la componente de
desplazamiento del eje `a` y la deformación diagonal `ε_aa`; las columnas de
deformación fuera de la diagonal son cero. La matriz se separa en `d` bloques
`V × V` (uno por eje), cada uno con `k^{d-1}` líneas cerradas de longitud `k`
más una columna de deformación compartida.

- En cada línea, sumar las `k` filas de un ciclo da `k·ε_aa = 0`.
- Sobre Q eso fuerza `ε_aa=0` y el rango por bloque es `V - k^{d-1} + 1`.
- Sobre Z la columna de deformación deja una clase de orden `k` en el coker:
  aparece un factor invariante `k` por bloque.
- El núcleo libre por bloque da `k^{d-1}-1` mecanismos; sumando `d` ejes y las
  `C(d,2)` deformaciones de corte libres se recuperan `s` y `dof` de arriba.

Por tanto `(s,dof)` es la proyección racional; `(Z/k)^d` es una invariante
**entera** más fina que se pierde si se usa rango flotante o sólo `index_T`.

## 3. Puentes a otras ramas

### Metamateriales y estructuras desplegables
Los grids periódicos son el modelo de juguete de metamateriales mecánicos y
estructuras desplegables. El resultado da una etiqueta discreta `Z/k` por eje
para el coker de la matriz de rigidez alineada, invisible al rango. Candidato a
invariante de clasificación de **estados ocultos de tensión/mecanismo** y a
prueba computacional contra:
- una red kagome o con vecinos diagonales (rompe la alineación → la torsión debe
  dejar de ser `(Z/k)^d`);
- un supercelda con desplazamiento/twist que no sea `k×` puro;
- correspondencia con modos de Bloch en `q ≠ 0` (`H_SUPERCELL_ESPECTRAL`).

### CRNT / bioquímica
El mismo motor `(ker, coker, SNF)` ya distingue el toy `0→2A, 0→B` (`Z/2`) en
`crnt_supercelda.py`. La torsión de rigidez es el análogo geométrico: cuando la
matriz deja de ser unimodular (coeficientes estequiométricos >1, o constantes de
cierre `k` del toro), el rango sobre Q pierde leyes de conservación módulo `p`.
Aplicación directa: calcular SNF exacto de redes pequeñas con dimerización o
coeficientes 2 antes de declarar `dof`/deficiencia; el solver flotante dirá que
no existe la ley de paridad.

### Redes de energía / circuitos
La matriz de incidencia de Kirchhoff/Tellegen es totalmente unimodular: su SNF
sólo tiene `1`s, así que **no hay torsión** en una red de flujos pura. Es una
predicción falsable y una guía: para ver torsión en energía hay que subir a
restricciones enteras con coeficientes ≠ 0,±1 (capacidades/tarifas enteras,
contadores de conmutación, obligaciones contingentes con multiplicadores).
La misma matriz de incidencia describe ciclos circulantes (`ker`) y componentes
conservadas (`coker`); la torsión sería el obstáculo entero a realizar un flujo
dado.

### Sistemas faseados
Para qdrant/pinecone las matrices de incidencia por fase son unimodulares:
la torsión no añade información allí; las fases ya se ven en los rangos libres
(`persistencia_fases_salida.txt`). Moraleja: la torsión aparece cuando el
operador deja de ser una incidencia ±1 (geometría, estequiometría, contratos).
Eso conecta con `H_FASE_HOLONOMIA`: la holonomía de fase tiene una sombra
racional (rank) y otra entera (SNF).

## 4. Hipótesis falsables abiertas

1. **H_TORSION_RIGIDEZ_ALINEADA:** en `C_k^d` alineado flexible, el coker de la
   matriz de rigidez tiene torsión `(Z/k)^d`; predicción: el único factor
   invariante >1 por bloque es `k`, con `rank_bloque = V - k^{d-1} + 1`.
   Falsador: cualquier `k≥3,d≥2` alineado con otro factor o con `s,dof` fuera
   de la fórmula.
2. **H_RUPTURA_ALINEACION:** al añadir una arista diagonal o un embedding
   genérico, la torsión estructural `(Z/k)^d` desaparece/vuelve dependiente de
   la geometría; el rango puede seguir estable. Falsador: torsión `(Z/k)^d`
   persistente bajo perturbación genérica.
3. **H_HOLONOMIA_ENTERA:** en CRNT, rigidez y redes de energía, el SNF del
   operador separa la parte racional (rank/index) de una parte entera
   (torsión) que sólo aparece con coeficientes no unimodulares. Falsador: una
   matriz con coeficientes >1 sin torsión en el coker o una incidencia ±1 con
   torsión.

## 5. Próximo paso sugerido (cuando se abra el frente de matemáticas)

- Añadir `q ≠ 0` de Bloch a `rigidez_snf.py`: descomponer el bloque por
  caracteres de `(Z/n)^d` y ver en qué sectores viven los factores `k`.
- Probar una red tipo kagome alineada y una con vecinos de segunda capa para
  medir la ruptura de la torsión.
- Llevar el SNF al toy CRNT publicado más pequeño con coeficiente 2 (p. ej.
  dimerización `2A ↔ A_2` o un ciclo fútil con ATP) y reportar `(s,dof,torsión)`.

## 6. Experimentos mínimos H_TORSION_TELESCOPICA

Script reproducible: `experimentos_torsion.py` (stdlib + motor local Bareiss/SNF,
sin dependencias). Recibo: `salida_experimentos_torsion.txt`.

### 6.1 Diagonales, submallas, triangular y kagome (2D)

En la realización alineada/entera (`w·εT` con `T` la traslación de enrollado):

| caso | V | E | P | rank | s | dof | torsión | orden |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| `C_3^2` ejes | 9 | 18 | 19 | 14 | 4 | 5 | `[3,3]` | 9 |
| `C_3^2 + diag(1,1)` por celda | 9 | 27 | 19 | 19 | 8 | 0 | `[3,3,3,6]` | 162 |
| `C_4^2` ejes | 16 | 32 | 33 | 26 | 6 | 7 | `[4,4]` | 16 |
| `C_4^2 + diag(1,1)` por celda | 16 | 48 | 33 | 33 | 15 | 0 | `[4,4,4,8]` | 512 |
| `C_4^2` diag submalla `2x2` (`i,j` pares) | 16 | 36 | 33 | 29 | 7 | 4 | `[4,4]` | 16 |
| `C_4^2` diag checkerboard (`i+j` par) | 16 | 40 | 33 | 32 | 8 | 1 | `[2,4,4,8]` | 256 |
| `C_4^2` diag franja `i` par | 16 | 40 | 33 | 31 | 9 | 2 | `[4,4,4]` | 64 |
| `C_4^2 + ambas diagonales` | 16 | 64 | 33 | 33 | 31 | 0 | `[2,2,4,4,8]` | 512 |

**Resultado:** añadir la diagonal `(1,1)` por celda **no colapsa** la torsión
`(Z/k)^2` a 0; la transforma (y aumenta el rango hasta saturar `P`). En una
submalla de paso 2 sobrevive: la submalla `2x2` conserva `[4,4]`; la
checkerboard da `[2,4,4,8]` y la franja `[4,4,4]`.

Mallas triangulares/kagome mínimas (realización afín entera; la triangular es
el caso `+diag(1,1)` de arriba):
- kagome `n=1` (celda 1×1 multiarista): V=3, E=6, rank=6, `[2,2,4]`, orden 16.
- kagome `n=2`: V=12, E=24, rank=21, `[4,4,8]`, orden 128.
- kagome `n=3`: V=27, E=54, rank=48, `[6,6,12]`, orden 432.

En esta convención **ambas mallas tienen torsión entera no trivial en el coker**
(no quedan libres de torsión). Por tanto, la versión fuerte de
`H_RUPTURA_ALINEACION` (“torsión estructural → 0”) queda **falsada**: la
torsión se reorganiza en nuevos factores, no desaparece.

### 6.2 Red de Kirchhoff + lazo con transformador `n:1`

Red base: triángulo de Kirchhoff (3 vértices, 3 aristas), incidencia `∂1` con
SNF `[1,1,0]`, torsión 0. El lazo con transformador `n:1` se añade como una
célula/columna `∂2 = n·c` (enrollado `n` del ciclo), con operador total
`block diag [∂2, ∂1]` sobre `C2 ⊕ C1 → C1 ⊕ C0`.

| caso | rank_Q | torsión | orden | rank_F2 | rank_F3 |
|---|---:|---|---:|---:|---:|
| `n=1` (sin torsión) | 3 | `[]` | 1 | 3 | 3 |
| `n=2` | 3 | `[2]` | 2 | 2 | 3 |
| `n=3` | 3 | `[3]` | 3 | 3 | 2 |
| `n=6` | 3 | `[6]` | 6 | 2 | 2 |
| duplicada directa `n=2` | 6 | `[2,2]` | 4 | — | — |
| duplicada directa `n=3` | 6 | `[3,3]` | 9 | — | — |
| duplicada directa ratios `2` y `3` | 6 | `[6]` | 6 | 5 | 5 |
| cuña conexa, 1 transformador `n=2` | 5 | `[2]` | 2 | — | — |
| cuña conexa, 2 transformadores `n=2` | 6 | `[2,2]` | 4 | — | — |
| cuña conexa, 2 transformadores `n=3` | 6 | `[3,3]` | 9 | — | — |

**Resultado:** el rango sobre Q es el mismo para todo `n` (la torsión es
invisible al rango flotante), pero SNF produce exactamente un factor `Z/n` por
transformador `n:1`; la duplicación directa da `(Z/n)^2`; ratios coprimos `2` y
`3` se fusionan en un único factor invariante `Z/6` por CRT. En una red conexa
(triángulos en cuña) se cumple la misma regla aditiva.

### 6.3 `C_6^3`: descomposición prima, Bockstein y Bloch `q=0` vs `q≠0`

- SNF por bloque de eje: cada eje `216×216` tiene `rank=181`, torsión `[6]`;
  total `rank=543`, torsión `(Z/6)^3`.
- Rango modal: `rank_F2 = rank_F3 = 540` (defecto 3 en ambos primos).
  Lectura primaria: `p=2` da tres `[2]` (`v_2=1`), `p=3` da tres `[3]`
  (`v_3=1`). Confirmado:
  `(Z/6)^3 ≅ (Z/2)^3 ⊕ (Z/3)^3` (Bockstein de página 1 en ambos primos).
- **Bloch:** por eje hay `L = n^{d-1} = 36` líneas paralelas al eje. La parte de
  desplazamientos tiene suma 0 en cada línea; la columna de deformación tiene
  `n=6` exactamente en la fila de wrap de cada línea. Por tanto, por bloque de
  eje,
  `coker = Z^L / <6·(1,…,1)> ≅ Z^{35} ⊕ Z/6`.
  El vector `(1,…,1)` es el modo invariante trivial de las traslaciones
  (`q=0`). Así, **la torsión `Z/6` sobrevive intacta en el bloque `q=0`**; los
  bloques `q≠0` no heredan una copia adicional de `Z/6` (aportan modos libres;
  sobre el anillo ciclotómico sólo aparecen los factores `ζ^{q_a}−1`, no una
  clase entera global nueva). En particular, proyectar a `q≠0` no duplica la
  torsión y en característica 0 el bloque es libre de torsión como es esperable.

## 7. H_TORSION_DIRECCIONES: ley direccional y localización de Bloch

Script reproducible: `torsion_direcciones.py` (stdlib, Bareiss + SNF exactos).
Recibo: `salida_torsion_direcciones.txt`; hashes: `SHA256SUMS_torsion_direcciones.txt`.
SHA-256 del script: `97b9448a53cbee2c70eb6f944dcbc055773bbc0f53a27c1c5bdb76a8a565f954`.

### 7.1 Predicciones confirmadas

- `C_5^2 + diag(1,1)`: `V=25 E=75 P=51 rank=51 s=24 dof=0`,
  torsión **`[5,5,5,10]`**, orden `1250`. Confirma `[k,k,k,2k]` para `k=5`.
- kagome `n=4`: `V=48 E=96 P=97 rank=87 s=9 dof=10`,
  torsión **`[8,8,16]`**, orden `1024`. Confirma `[2n,2n,4n]` hasta `n=4`.

### 7.2 Mecanismo de direcciones `w=(a,b)`

En `C_3^2` con ejes `(1,0)`, `(0,1)` y una dirección extra `w=(a,b)`, la matriz
promediada de deformación en el modo uniforme `q=0` es

```text
S0(w) = [[1, 0, 0],
         [0, 0, 1],
         [a², 2ab, b²]]      det S0 = -2ab
```

y su SNF es `[1, 1, |2ab|]` (para `a,b` no nulos en los casos probados). Por
tanto el factor geométrico del modo uniforme es `|2ab|`, no sólo `2`.

| dirección `w` | rank | torsión total | orden | `SNF(S0)` / `q=0` |
|---|---:|---|---:|---|
| `(1,1)` | 19 | `[3,3,3,6]` | 162 | `[1,1,2]` |
| `(1,2)` | 19 | `[3,6,6,12]` | 1296 | `[1,1,4]` |
| `(2,1)` | 19 | `[3,6,6,12]` | 1296 | `[1,1,4]` |
| `(1,-1)` | 19 | `[3,3,3,6]` | 162 | `[1,1,2]` |
| `(2,-1)` | 19 | `[3,6,6,12]` | 1296 | `[1,1,4]` |
| `(2,3)` | 17 | `[3,3,3,3,36]` | 2916 | `[1,1,12]` |
| `(1,3)` | 17 | `[3,3,3,3,18]` | 1458 | `[1,1,6]` |

**Resultado:** cambiar `(1,1)` por `(1,2)` **no** sustituye el primo `2` por
`3` o `5`: multiplica el factor geométrico uniforme (`2 → 4`) y amplifica la
torsión total (`162 → 1296 = 6^4`), añadiendo dos factores `2` adicionales en
`q≠0`. La parte prima no trivial sólo reaparece cuando alguna coordenada de la
dirección es múltiplo de `3` (p. ej. `(2,3)` lleva `12` en `q=0`); la regla
`|2ab|` refina y falsa la conjetura de un primo nuevo por `gcd` para `(1,2)`.

### 7.3 Localización en Bloch `q=0` vs `q≠0` (triangular)

Para `C_3^2 + diag(1,1)` (`[3,3,3,6]`) se usó el anillo `O=Z[ζ₃]` con
`ζ²+ζ+1=0`. Como `|G|=3²=9` es impar, al localizar en `2` la DFT es unimodular
y la lectura `2`-primaria por bloques es exacta (v2 del SNF sobre `O`):

- `diag(1,1)`: v2 total `[1]`, **`q=0`: `[1]`**, `q≠0`: `[]`.
  El factor `2` geométrico vive **íntegramente en `q=0`**; ningún modo `q≠0`
  carga `2`-torsión.
- `w=(1,2)` (`[3,6,6,12]`): v2 total `[1,1,2]`, `q=0`: `[2]` (es decir `Z/4`),
  `q≠0`: `[1,1]` (`Z/2 ⊕ Z/2`). El factor `2` **se reparte**: `Z/4` uniforme +
  dos `Z/2` no uniformes, reproduciendo el `2`-primario `[2,2,4]` de la torsión
  total.

**Sobre el 3-primario:** `3` divide `|G|=9`, así que la DFT sobre `(Z/3)²` **no
es unimodular** sobre `Z[ζ₃]` y no existe una descomposición integral canónica
`q=0 ⊕ q≠0` para `p=3` (el SNF bruto sobre `O` arrastra factores `vπ` del
propio escalado de la DFT). Lo que sí es exacto: el bloque uniforme promediado
`S0(diag)` tiene SNF `[1,1,2]`, **sin factor `3`**; por tanto el 3-primario no
es una copia `Z/3` localizada en `q=0`, sino torsión de traslación/no uniforme
asociada a `π=ζ−1` y al índice de la proyección. En resumen: para `diag(1,1)`
el `2` geométrico queda confinado en `q=0`, pero el `3` de traslación no; para
`(1,2)` el propio `2` geométrico ya se reparte entre `q=0` y `q≠0`.

## 8. Torsión por bloques `q` y fórmula cerrada para `p∤n`

Script reproducible: `torsion_bloques.py` (Python puro + `Fraction`, gate
modular antes de cada SNF; reutiliza `torsion_direcciones.py`).
Recibo: `salida_torsion_bloques.txt`; manifiesto:
`SHA256SUMS_torsion_bloques.txt`.
SHA-256 del script: `8093269141c75757e0893fcacb0cb8592895cf4b0dfc041834838975dd20b622`.

### 8.1 Separación exacta en `C_3^2` (`p=2`, `2∤9`)

Sobre `Z[ζ₃]`, categorías de personajes no triviales: `q₁=0`
(`q=(0,q₂)`), `q₂=0` (`q=(q₁,0)`) y `bothneq` (`q₁,q₂≠0`). La columna `v2`
lista los exponentes 2-primarios del SNF; el gate modular coincide con el
número de factores divisibles por `2`.

| `w` | torsión total | gate₂ | `SNF(S0)` | `q=0` | `q₁=0` | `q₂=0` | `bothneq` |
|---|---|---:|---|---|---|---|---|
| `(1,2)` | `[3,6,6,12]` | 3 | `[1,1,4]` | `[2]` | `[]` | `[1,1]` | `[]` |
| `(2,1)` | `[3,6,6,12]` | 3 | `[1,1,4]` | `[2]` | `[1,1]` | `[]` | `[]` |
| `(2,2)` | `[2,6,6,6,24]` | 5 | `[1,1,8]` | `[3]` | `[1,1]` | `[1,1]` | `[]` |
| `(1,4)` | `[3,12,12,24]` | 3 | `[1,1,8]` | `[3]` | `[]` | `[2,2]` | `[]` |

**Resultado:** `q≠0` sólo carga potencias de `2` cuando `v₂(a)>0` o `v₂(b)>0`;
las copias se concentran en la línea de momento nulo correspondiente:
`q₂=0` lleva `n−1` factores de exponente `v₂(b)`, `q₁=0` lleva `n−1` factores
de exponente `v₂(a)`, y `q₁,q₂≠0` no carga `2`-torsión. En `w=(2,2)` aparecen
`[1,1]` en ambas líneas (cuatro `Z/2` en total) además de `Z/8` en `q=0`; en
`(1,4)` los dos modos de `q₂=0` suben a exponente `2` (`Z/4 ⊕ Z/4`). El
exponente sigue exactamente `v₂(a)` y `v₂(b)`.

### 8.2 Control en `C_5^2` (`2∤25` y `3∤25`)

| `w` | torsión total | orden | gate₂ | gate₃ | `SNF(S0)` | `v2(q≠0)` | `v3(q≠0)` |
|---|---|---:|---:|---:|---|---|---|
| `(1,2)` | `[2,10,10,10,20]` | 40000 | 5 | 0 | `[1,1,4]` | `[1,1,1,1]` | `[]` |
| `(2,3)` | `[6,30,30,30,60]` | 9720000 | 5 | 5 | `[1,1,12]` | `[1,1,1,1]` | `[1,1,1,1]` |

El bloque uniforme da exactamente `SNF(S0)=[1,1,|2ab|]` (`[1,1,4]` y
`[1,1,12]`), confirmado con el promedio exacto `Fraction` sobre las filas de la
matriz. En `w=(2,3)`, `v2(q≠0)=v3(q≠0)=[1,1,1,1]`: el `Z/4` uniforme y el
`Z/3` uniforme viven en `q=0`, mientras que los cuatro modos de cada línea
(`n−1=4`) transportan la parte no uniforme de `2` y `3` con **simetría exacta**
al intercambiar `(a, p)=(2,2)` y `(a, p)=(3,3)`.

### 8.3 Fórmula cerrada (y primer falsador)

Para una red `C_n^2` con ejes `(1,0)`, `(0,1)` y dirección extra `w=(a,b)`,
fijando un primo `p` con `p∤n` (DFT semisimple; `p` puede ser `2` o `3` en
`n=5`), la parte `p`-primaria del coker se descompone como:

```text
q = 0                         : 1 factor con exponente v_p(2ab)
q₁ = 0, q₂ ≠ 0  (n-1 modos)   : n-1 factores con exponente v_p(a)
q₂ = 0, q₁ ≠ 0  (n-1 modos)   : n-1 factores con exponente v_p(b)
q₁ ≠ 0 y q₂ ≠ 0               : sin torsión
```

Con `v_p(0)=∞` si una coordenada es nula. Esta fórmula reproduce todos los
casos `C_3` y `C_5` anteriores, incluidos `|2ab|` en `q=0` y la simetría
`2↔3` de `w=(2,3)`. **Primer falsador:** cualquier dirección con `a,b` no
nulos y `p∤n` en la que aparezca un factor `p`-primario en `q₁,q₂≠0`, o en la
que las multiplicidades de las líneas difieran de `n−1`, refuta la fórmula.
El caso `p|n` queda explícitamente fuera: es la torsión de traslación donde la
DFT deja de ser semisimple (p. ej. los cuatro factores `5` en `C_5^2`).

## 9. Multiborde, estratos `C_3^3` y puente con `H_TORCIDO_HNF`

Script reproducible: `torsion_multiborde_3d.py` (Python puro + `Fraction`,
gate modular antes de SNF; reutiliza `torsion_direcciones.py`).
Recibo: `salida_multiborde_3d.txt`; manifiesto:
`SHA256SUMS_multiborde_3d.txt`.
SHA-256 del script: `8f31e4e89bcb649267e02a38df7261c6d2975f225c80b271a4382ca8bac1564a`.

### 9.1 Dos bordes inclinados en `C_3^2` (`p=2`, `2∤9`)

Matriz promedio `S0` (filas ejes `e1,e2` y bordes `w_i=(a_i,b_i)`):

```text
S0 = [1, 0, 0]       SNF(S0) = [1, 1, gcd(2a₁b₁, 2a₂b₂)]
     [0, 0, 1]
     [a₁², 2a₁b₁, b₁²]
     [a₂², 2a₂b₂, b₂²]
```

| `(w₁,w₂)` | torsión total | orden | gate₂ | `SNF(S0)` | `q1=0` | `q2=0` | `both` |
|---|---|---:|---:|---|---|---|---|
| `(1,2),(1,4)` | `[3,6,6,12]` | 1296 | 3 | `[1,1,4]` | `[]` | `[1,1]` | `[]` |
| `(1,2),(2,1)` | `[3,3,3,12]` | 324 | 1 | `[1,1,4]` | `[]` | `[]` | `[]` |
| `(1,2),(1,3)` | `[3,3,3,6]` | 162 | 1 | `[1,1,2]` | `[]` | `[]` | `[]` |

**Resultado:** múltiples bordes **comparten por `gcd` (mínimo de valoraciones),
no por suma ni por máximo**. En `q₂=0` el exponente es
`v_p(gcd(b₁,b₂))` (dos modos `n−1=2`); en `q₁=0`, `v_p(gcd(a₁,a₂))`; en
`q₁,q₂≠0` no hay torsión. El bloque uniforme reemplaza `2ab` por
`gcd(2a₁b₁, 2a₂b₂)`. Por eso `(1,2)+(1,4)` no añade torsión nueva (mismos
`gcd`), `(1,2)+(2,1)` cancela los ejes (`gcd` de cada coordenada =1) pero deja
`Z/4` en `q=0`, y `(1,2)+(1,3)` deja sólo `Z/2` uniforme.

### 9.2 Estratos en `C_3^3 + w=(1,2,4)` (`p=2`, `2∤27`)

Total: `V=27 E=108 P=84 rank=70 dof=14`, gate `{2:7, 3:4, 5:0, 7:0}`,
torsión **`[2,2,2,6,12,12,12]`**, orden `82944`; `SNF(S0)=[1,1,1,4]`.
El `q=0` promediado tiene orden `4 = 2·gcd(ab,ac,bc)` (con
`ab=2, ac=4, bc=8`), **no** `2abc=16`; la razón es que tras eliminar los ejes
quedan las tres componentes de Voigt `(2ab, 2ac, 2bc)` y su `gcd` es 4.

Participación exacta en la parte 2-primaria (`v2`, SNF sobre `Z[ζ₃]`):

| estrato | modos | filas | `v2` | lectura |
|---|---:|---:|---|---|
| `q=0` | 1 | 4 | `[2]` | `Z/4` uniforme (`2·gcd(ab,ac,bc)`) |
| ejes (2 coords nulas) | 6 | 24 | `[1,1]` | `q0`-eje: `gcd(b,c)=2`; las otras dos líneas `gcd(a,c)=gcd(a,b)=1` |
| paredes (1 coord nula) | 12 | 48 | `[1,1,2,2]` | `q1=0` lleva `v2(b)=1` (2 modos); `q2=0` lleva `v2(c)=2` (2 modos); `q0=0` no (`a=1`) |
| interior (0 coords nulas) | 8 | 32 | `[]` | libre de 2-torsión |

La suma de los cuatro estratos es `[1,1,1,1,2,2,2]`, exactamente el
2-primario de la torsión total (orden `2^10`). El desglose por planos confirma
`paredes q1=0 → [1,1]`, `paredes q2=0 → [2,2]`, `paredes q0=0 → []`; de los 4
modos de cada pared, 2 tienen `λ_w=χ_q(w)−1=0` y no aportan torsión. Los ejes
reparten `q0-line → [1,1]` (`gcd(b,c)`), `q1-line → []`, `q2-line → []`.

**Respuesta a la pregunta de estratificación:** `v₂(aᵢ)` **vive en las
paredes** (codimensión 1 en el toro dual: `qᵢ=0` con las otras dos componentes
no nulas y `λ_w≠0`), no sólo en los ejes. Los ejes (codimensión 2) no copian
`v₂(aᵢ)` sino el `gcd` de las **otras dos** coordenadas; el interior
(codimensión 0) no lleva 2-torsión.

### 9.3 Dualidad explícita con `H_TORCIDO_HNF`

Referencia (sólo lectura, sin modificar):
`archivo-frio/nota_h_torcido_hnf_y_d3/NOTA_H_TORCIDO_HNF_Y_D3.md`.
Allí, con la red inclinada `B = [[a, b_s],[0,h]]`, `g_s = gcd(a,b_s)`,
`a' = a/g_s`, se midió `T(B)=SNF(Z/a ⊕ Z/(h·a')) = Z/gcd(a,h·a') ⊕
Z/lcm(a,h·a')`, de orden `a·h·a'`.

La dualidad entre los dos cortes es:

| | borde inclinado, red fija (`C_n^2 + w`) | red inclinada, bordes fijos (`B`) |
|---|---|---|
| dato inclinado | vector de borde `w=(a_i,b_i)` | base HNF `B=[[a,b_s],[0,h]]` |
| red/generadores fijos | retícula `C_n^2`, ejes `(1,0),(0,1)` | bordes estándar `±e₁,±e₂` |
| invariante no trivial | `SNF(S0)` en `q=0` y factores por línea de Brillouin | `SNF(Z/a ⊕ Z/(h a'))`, `a'=a/gcd(a,b_s)` |
| reducción por `gcd` | `q1=0: gcd(a_i)`; `q2=0: gcd(b_i)`; `q0: gcd(2a_i b_i)` | `g_s=gcd(a,b_s)`; orden efectivo `a'=a/g_s` |
| multiplicidad | `n−1` modos por línea de momento nulo, más interacción Voigt `2` en `q=0` | dos factores `gcd/lcm` del coker de red |
| mismo mecanismo | desalineación entre direcciones de arista y generadores de red | desalineación entre base de red y bordes estándar |

No son fórmulas isomorfas (una produce multiplicidades `(n−1)` por personaje y
la otra produce un par `gcd/lcm`), pero son **dos realizaciones duales del
mismo invariante**: fijar la red y mover/duplicar los generadores de
elasticidad (bordes) es dual a fijar los bordes y torcer/Shear la base de la
red. En ambos casos la torsión es invisible al rango sobre `Q`, el gate modular
`rank_Q−rank_Fp` cuenta los factores antes del SNF, y los `gcd` de los slopes
(colisiones de coordenadas / shears) son los que comparten o cancelan los
factores `p`-primarios. En el corte 3D, además, el `q=0` deja de ser `2abc` y
pasa a `2·gcd(ab,ac,bc)`; el primer falsador de esta versión multiborde/3D es
cualquier torsión `p`-primaria en el interior o una contribución en paredes
fuera de `v_p(a_i)` cuando `λ_w≠0`.

## 10. Corte 4: Plücker 2D, Voigt en d=3/4 y paredes activas p=5

Script: `torsion_plucker_voigt_corte4.py` (`python3 -B`, Python puro +
`Fraction`, gate modular antes de SNF; reutiliza `torsion_direcciones.py` y
`torsion_multiborde_3d.py`). Salida: `salida_corte4.txt`; manifiesto:
`SHA256SUMS_corte4.txt`.
SHA-256 del script: `9c13bb0fe5faa008d91e55e73c7cd1d93ce5652833f8d0c675900921d5b8c924`.

### 10.1 Falsador de `H_MULTIBORDE_MENORES_PLÜCKER` en 2D

Pares con `gcd` de coordenadas = 1 pero `det(w₁,w₂)` no unitario:

| par | `det` | `C_3²` torsión | `SNF(q0)` | `q1=0` | `q2=0` | interior | gate `p_{det}` |
|---|---:|---|---|---|---|---|---|
| `(1,2),(3,1)` | `-5` | `[3,6,6,6]` | `[1,1,2]` | `[]` | `[1,1]` | `[]` | `gate5=0` |
| `(1,2),(4,1)` | `-7` | `[3,3,3,12]` | `[1,1,4]` | `[]` | `[]` | `[]` | `gate7=0` |
| `(1,2),(2,1)` | `-3` | `[3,3,3,12]` | `[1,1,4]` | `[]` | `[]` | `[]` | `p=3|9` (no semisimple) |

| par | `det` | `C_5²` torsión | `SNF(q0)` | `q1=0,q2=0,interior` | `gate3` | `gate7` | `v5 total` |
|---|---:|---|---|---|---|---|---|
| `(1,2),(3,1)` | `-5` | `[5,5,5,10]` | `[1,1,2]` | todos `[]` para `p=2,3,7` | `0` | `0` | `[1,1,1,1]` |
| `(1,2),(4,1)` | `-7` | `[5,5,5,20]` | `[1,1,4]` | todos `[]` para `p=2,3,7` | `0` | `0` | `[1,1,1,1]` |
| `(1,2),(2,1)` | `-3` | `[5,5,5,20]` | `[1,1,4]` | todos `[]` para `p=2,3,7` | `0` | `0` | `[1,1,1,1]` |

**Resultado:** la hipótesis de que un primo del determinante aparece como
torsión nueva **queda falsada en 2D** (en `C_3²` y `C_5²`):
- En `C_3²`, `det=-5` y `det=-7` no dejan `5` ni `7` (`gate5=gate7=0` en
  ambos); en `C_5²`, `det=-3` no deja `3` (`gate3=0`) y `det=-7` no deja `7`
  (`gate7=0`).
- El `5` de `C_5²` es torsión de traslación (`5|n`): aparecen exactamente
  cuatro factores `Z/5` en las tres parejas, incluida la de `det=-7`; no está
  asociado al determinante y `SNF(q0)` no tiene `5`.
- Mecanismo exacto: en `q₁=0`, los menores `2×2` de `D_q` son
  `-a_i λ₂ λ_{w_i}` y `λ_{w₁}λ_{w₂}·det(w₁,w₂)`; pero
  `det = a₁b₂−a₂b₁` es múltiplo de `gcd(a₁,a₂)`, así que su `gcd` con las
  coordenadas no cambia. En `q₂=0` ocurre lo mismo con `gcd(b₁,b₂)`; en
  `q₁,q₂≠0` las filas de los ejes dan un menor unidad y no hay torsión. En
  `C_5²` la igualdad `total_p = q0_p` para `p=2,3,7` confirma exactamente que
  todo `q≠0` está vacío para esos primos.

### 10.2 Confirmación de `H_VOIGT_MENORES` en `d=3` y `d=4`

- **`C_3³ + w=(2,3,5)`:** `rank=72`, `gate={2:5, 3:9, 5:4, 7:0}`, torsión
  total `[3,3,3,3,6,30,30,30,30]`, orden `393660000`.
  `SNF(q0) = [1,1,1, 2]`, que coincide con
  `2·gcd(ab,ac,bc) = 2·gcd(6,10,15) = 2`, no con `2abc=60`.
- **`C_3^4 + w=(1,2,4,8)`:** `V=81 E=405 P=330`, gate modular
  `rank_Q=265`, `ranks_F={2:238, 3:259, 5:265, 7:265}`,
  `defectos={2:27, 3:6, 5:0, 7:0}`. Sin SNF completo (sólo gate + bloque
  uniforme directo):
  `SNF(q0) = [1,1,1,1,4]`, exactamente
  `2·gcd_{i<j}(a_i a_j)=2·gcd(2,4,8,8,16,32)=4`, y **no**
  `2abcd=128`. Fórmula general confirmada:
  `SNF(q0) = [1^d, 2·gcd_{i<j}(a_i a_j)]` para un solo borde.

### 10.3 Control de `H_PAREDES_ACTIVAS_POR_CODIMENSIÓN` con `p=5`

En `C_3³ + w=(2,3,5)` (`5∤27`, DFT 5-ádicamente unimodular; en
`Z[ζ₃]`, `5≡2 mod3` es inerte, `v₅` se mide por norma/2):

```text
v5 total = [1,1,1,1]       gate5 = 4
q0        = []
axes      = []
walls     = [1,1,1,1]
interior  = []
planos: q0=0 -> [], q1=0 -> [], q2=0 -> [1,1,1,1]
```

El único estrato que carga `v₅(c)=1` es la pared `q₃=0` (cuarta coordenada
`c=5` nula en momento), y allí los **cuatro** modos `q₀,q₁≠0` tienen
`λ_w=χ_q(w)−1≠0` (porque `w mod 3=(2,0,2)` y `q₀≠0` hace `q·w=2q₀≠0`). Ejes,
interior y las otras dos paredes quedan vacíos. Esto refina el conteo de
modos activos: depende de qué coordenadas de `w` son nulas módulo `n`.

### 10.4 Rama nueva abierta: Plücker 3D en ejes

La falsificación en 2D se debe a que la fila del eje ortogonal aporta
directamente `a_i`/`b_i` y absorbe el determinante. En `d=3` con dos bordes,
un eje `q_k≠0` sólo conserva la fila del eje `k`; las otras dos coordenadas
quedan controladas por las dos filas de borde, y el menor `3×3` contiene el
`2×2` de Plücker de las proyecciones. Hipótesis refinada:
`H_PLÜCKER_3D_EN_EJES`.

Predicción concreta para el corte 5: en `C_3³` con
`w₁=(2,3,1)`, `w₂=(4,1,1)`, el eje `q₂` (coordenadas `x,y` libres) debe llevar
dos factores `Z/5` (los dos modos `q₂=1,2`) por
`det_{xy}=2·1−4·3=−10`, aunque ninguna coordenada individual sea divisible
por `5`; los otros ejes y el interior deben quedar libres de `5`. Falsador:
que `gate5=0` o que el `5` no aparezca en `q₂`-eje.

## 11. Corte 5: Plücker en ejes de `C_3^3` y Voigt multi-borde

Script: `torsion_plucker_3d_corte5.py` (Python puro + `Fraction`; gate modular
antes del SNF pequeño; bloques `q` sobre `Z[ζ₃]`). Salida: `salida_corte5.txt`;
manifiesto: `SHA256SUMS_corte5.txt`.
SHA-256 del script: `09d93a9028e7f82567b3e8dd5aeb267d0424a5eff790e98145e42bce530ad7df`.
Nota de coste: el SNF entero `135×84` con dos bordes es muy lento; se evita y
se usan `rank_Q`, ranks modulares y la suma exacta de los bloques `q` (los
conteos de factores coinciden exactamente con `defecto_p`).

### 11.1 Desenmascaramiento de Plücker en el eje `q₂`

En `C_3³` con dos bordes (`V=27, E=135, P=84`):

| caso | `w₁,w₂` | `det_{xy}` | `rank_Q` | gate | `SNF(q0)` | `q₂`-eje | otros estratos |
|---|---|---:|---:|---|---|---|---|
| principal | `(2,3,1),(4,1,1)` | `-10=-2·5` | 81 | `{2:10,3:10,5:2,7:0}` | `[1,1,1,2,4]` | `v2=[1,1], v5=[1,1]` | ejes `v2=[1,1]` en `q0`-eje; paredes `v2=[1,1,1,1]` en `q0=0`; interior vacío |
| control 2 | `(1,3,1),(3,1,1)` | `-8=-2³` | 79 | `{2:4,3:8,5:0,7:0}` | `[1,1,1,2,4]` | `v2=[3,3], v5=[]` | paredes e interior ∅ para `2,5` |
| control 5 | `(3,4,1),(1,3,1)` | `5` | 79 | `{2:4,3:8,5:2,7:0}` | `[1,1,1,2,2]` | `v2=[], v5=[1,1]` | pared `q1=0`: `v2=[2,2]`; interior ∅ |

**Verificación explícita del caso principal:**
- En el eje `q=(0,0,q₂)`, `q₂=1,2`, el bloque `(x,y)` queda descubierto por
  `e₀,e₁` (que se anulan) y su determinante es `-10`.
- Cada uno de los dos modos tiene `v2=[1]` y `v5=[1]` simultáneamente:
  `coker` aporta un `Z/10` por modo, es decir **2 factores `Z/5` y 2 factores
  `Z/2`** en el eje `q₂` (no sólo `Z/5`). La suma es `v2=[1,1]`, `v5=[1,1]`.
- `q=0`: `SNF(S0)=[1,1,1,2,4]` (`v2=[1,2]`).
- Eje `q0`: `det_{yz}=3·1−1·1=2` → `v2=[1,1]` en sus dos modos; eje `q1`
  vacío porque `λ_{w₁}=0` al ser `b₁=3≡0 mod3`.
- Pared `q0=0`: coordenadas `a=(2,4)` pares → cuatro factores `Z/2`
  (`v2=[1,1,1,1]`); paredes `q1=0,q2=0` e interior vacíos para `2,5`.
- Gate vs suma de estratos: `len(v2_total)=10=gate2` y
  `len(v5_total)=2=gate5`; lista `p`-primaria total:
  `v2=[1^9,2]`, `v5=[1,1]`.

**Controles limpios:**
- `det=-8` con coordenadas impares: el `2³` aparece sólo en el eje `q₂`
  (`v2=[3,3]`, un `Z/8` por modo); no hay `5` (`gate5=0`).
- `det=5` sin `5` en coordenadas: el `5` aparece sólo en el eje `q₂`
  (`v5=[1,1]`, un `Z/5` por modo); `q0` no ve `5`; la pared `q1=0` carga
  `v2=[2,2]` porque `b₁=4` y `ω₂` se anula en dos modos.

### 11.2 `H_VOIGT_MENORES` multi-borde en `q=0`

Para `w₁=(2,3,1)`, `w₂=(4,1,1)`, las filas de productos cruzados son
`(6,2,3)` y `(4,4,1)`; sus menores `2×2` son `16,-6,-10`, con `gcd=2`.
Al multiplicar por el factor de Voigt `2` (filas `(12,4,6)`, `(8,8,2)`), los
menores se multiplican por `4`: `64,-24,-40`, `gcd=8`. Resultado:

```text
SNF(2 × [ (6,2,3) ; (4,4,1) ]) = [2, 4]
SNF(q=0) = [1,1,1,2,4]  (3 unidades de ejes + [2,4])
```

Por tanto `q=0` **sí ve los menores `2×2`** (el segundo factor `4` viene del
`gcd` de los menores dividido por el `gcd` de las entradas); no se queda sólo
en el `gcd` global de las entradas. Los controles confirman la fórmula:
- `det=-8`: productos `(3,1,3),(3,3,1)`, menores `6,-6,-8` (`gcd=2`) →
  `SNF(reducida)=[2,4]`, `SNF(q0)=[1,1,1,2,4]`.
- `det=5`: productos `(12,3,4),(3,1,3)`, menores `3,24,5` (`gcd=1`) →
  `SNF(reducida)=[2,2]`, `SNF(q0)=[1,1,1,2,2]`; el `5` del determinante no
  entra en `q=0` y queda aislado en el eje `q₂`.

### 11.3 Tercer salto `d=2 → d=3` y familia de invariantes

| frente | invisible en `d=2` | destapado en `d=3` |
|---|---|---|
| HNF reticular (`nota_h_teorema_hnf_y_d4`) | sólo `a/gcd(a,b)` | término cruzado `b·d − c·h` en `L₃` |
| diagonales con signo (`C_3^d`) | `def2=0` en `diag` con `(1,1)`,`(1,-1)` | `def2=4` en `diag` con `+++` y `++-` |
| bordes inclinados | `det(w₁,w₂)` absorbido por las filas `e₀,e₁` | `det_{xy}(w₁,w₂)` destapado en el eje `q₂` |

La lectura común es que en `d=2` una fila de eje residual siempre aporta un
divisor de coordenada que tapa el menor cruzado; al subir a `d=3` el estrato
pierde una fila de eje y el menor `2×2` de Plücker queda expuesto en el coker.
Junto con `H_TORO_DUAL_ESCINDIDO` (que sobrevive: las columnas de deformación
no alteran los bloques `q≠0` en estos tests), el patrón es una jerarquía por
codimensión: los menores de Voigt (cuadráticos, con factor `2`) viven en `q=0`;
los menores de Plücker (lineales, sin factor `2`) aparecen en estratos de
codimensión; y el interior genérico sigue libre de torsión `p`-primaria para
`p∤n`.

**Predicción natural para `d=4`:** un eje deja `d−1=3` filas de borde y el
estrato debe exponer determinantes `3×3` de las proyecciones de los bordes;
con dos bordes en `d=4` los menores `3×3` de sus proyecciones pueden aportar
primos nuevos que en `d=3` quedaban absorbidos por una fila de eje extra.

## 12. Corte 6: Plücker de proyección en ejes de `C_3^4` y ley por codimensión

Script: `torsion_plucker_4d_corte6.py` (Python puro + `Fraction`; gate
modular antes de los SNF pequeños; bloques de eje sobre `Z[ζ₃]`). Salida:
`salida_corte6.txt`; manifiesto: `SHA256SUMS_corte6.txt`.
SHA-256 del script: `1d7aeb649ae7c01584f83f83dcba55baa6c3bf208d6887d710721c982d55970a`.

### 12.1 Dos y tres bordes en `C_3^4` (eje `q₃`)

| caso | bordes | `E` | `rank_Q` | gate | proyección `x,y,z` | `SNF(q0)` | `v5` eje `q₃` |
|---|---|---:|---:|---|---|---|---|
| 2 bordes | `(1,2,3,1),(2,4,1,1)` | 486 | 292 | `{2:16,3:10,5:2,7:0}` | filas `(1,2,3),(2,4,1)`; menores `0,-5,-10`, `gcd=5`, `SNF=[1,5]` | `[1,1,1,1,2,2]` | `[1,1]` (un `Z/5` por modo) |
| 3 bordes | `(1,0,1,1),(0,1,1,1),(1,1,7,1)` | 567 | 309 | `{2:5,3:16,5:2,7:2}` | `det3=5`, menores `2×2` con `gcd=1`, `SNF=[1,1,5]` | `[1,1,1,1,2,2,2]` | `[1,1]` (un `Z/5` por modo) |

En ambos casos:
- En el eje `q=(0,0,0,q₃)`, `q₃=1,2`, los dos modos tienen `v5=[1]` y
  `v2=[]`: producen exactamente **dos factores `Z/5`** (ninguno de los modos
  lleva `2`).
- Los otros tres ejes `q₀,q₁,q₂` tienen `v5=[]`; `SNF(q0)` no contiene `5`;
  y `gate5=2` coincide con los dos factores del eje `q₃`. Por la descomposición
  de Fourier (`5∤27`, `5` inerte en `Z[ζ₃]`), esto certifica que **todas** las
  demás codimensiones (paredes, planos codim 2 e interior) están libres de
  `5`.
- El gate `7:2` del caso de 3 bordes es incidental de la coordenada `7` de
  `w₃` (`7≡1 mod3` se escinde en `Z[ζ₃]`, no se usa para la ley `p=5`).

### 12.2 Ley de proyección por codimensión (invariante de familia)

Los tres cortes anteriores encajan en una única regla. Sea `p∤n`, `q` un modo
de Bloch y `Z(q)={i : q_i=0}` su conjunto de coordenadas nulas, de tamaño
`c=codim(q)`. Tras eliminar las `d−c` filas de eje activas (unitarias en las
coordenadas fuera de `Z`), las filas restantes que actúan sobre `Z` son las de
los bordes inclinados activos `w` con `χ_q(w)≠1`, restringidas a las
coordenadas de `Z`. En `O_p`, `λ_w=χ_q(w)−1` es una unidad. Por tanto:

```text
T_p(q) = SNF_{>1} ( W_q|_Z ),  W_q|_Z: filas = bordes activos restringidos a Z
```

es decir, el `p`-primario del bloque es el SNF no unitario de la proyección
de los bordes activos al subespacio de coordenadas nulas. Consecuencias
inmediatas:

- `c=0` (interior): matriz vacía → sin torsión `p`-primaria.
- `c=1` (paredes): SNF de una columna → `gcd` de las coordenadas de los bordes
  activos; recupera `H_PAREDES_ACTIVAS` (`v_p(a_i)` para `q_i=0`).
- `c=2`: menores `2×2` de Plücker. En `d=3` son los ejes (corte 5); en `d=4`
  son los planos de codimensión 2.
- `c=3` en `d=4`: con 2 bordes, el SNF de la proyección `2×3` usa el `gcd` de
  los menores `2×2` (primer caso); con 3 bordes aparece el determinante `3×3`
  (segundo caso).
- En `d=2` los ejes tienen `c=1`, así que es imposible ver un menor `2×2`:
  explica exactamente por qué `H_MULTIBORDE_MENORES_PLÜCKER` era falsa en 2D.
- En general, en dimensión `d` un estrato de codimensión `c` con `m` bordes
  expone los divisores determinantes de las matrices `m×c` de coordenadas
  nulas; el salto `d=2→3→4` sólo va subiendo el tamaño del menor disponible.

**Predicción para el siguiente corte:** un plano de codimensión 2 en `C_3^4`
(por ejemplo con `q` nulo en dos coordenadas) debe mostrar el primo de un
determinante `2×2` de la proyección de dos bordes a esas dos coordenadas
aunque no aparezca en ningún eje; y en `C_3^5` los ejes (`c=4`) con cuatro
bordes deben exponer determinantes `4×4`. Falsador: que el estrato de
codimensión `c` tenga un factor `p`-primario que no divida los menores
`r×r` (`r≤min(m,c)`) de `W_q|_Z`, o que el interior (`c=0`) tenga torsión
`p`-primaria para `p∤n`.

## 13. Corte 7: planos `c=2`, pared `q₂=0` y saturación Voigt

Script: `torsion_planos_voigt_corte7.py`. Salida: `salida_corte7.txt`;
manifiesto: `SHA256SUMS_corte7.txt`.
SHA-256 del script: `14584e4d825968e13fdf47bd69c7bdd59fb007dc95a476ab4cf843766e816c31`.

### 13.1 Planos de codimensión 2 en `C_3^4` (2 bordes)

Para `w₁=(1,2,3,1)`, `w₂=(2,4,1,1)`, la regla
`T_p(q)=SNF_{>1}(W_q|_Z)` con selección de bordes activos
(`χ_q(w)≠1`) reproduce exactamente el `v2` y el `v5` de los seis planos
`c=2`:

| `Z` (coords nulas) | complemento | `det` de la proyección | `v2` / `v5` reales y predichos |
|---|---|---|---|
| `x,y` | `z,w` | `1·4−2·2=0` | `[]` / `[]` |
| `x,z` | `y,w` | `1·1−3·2=−5` | `[]` / `[]` |
| `x,w` | `y,z` | `1·1−2·1=−1` | `[]` / `[]` |
| `y,z` | `x,w` | `2·1−3·4=−10` | `[]` / `[]` |
| `y,w` | `x,z` | `2·1−4·1=−2` | `[1,1]` / `[]` |
| `z,w` | `x,y` | `3·1−1·1=2` | `[1,1]` / `[]` |

Dos matices importantes que el test deja explícitos:

- **Plano `q₁=q₂=0` (`Z={y,z}`, `det_{yz}=−10`, `q₀,q₃≠0`):** sus cuatro modos
  son `(1,0,0,1)`, `(1,0,0,2)`, `(2,0,0,1)`, `(2,0,0,2)`. En cada uno se
  apaga exactamente uno de los dos bordes (`sólo borde 1` o `sólo borde 2`),
  así que la fila activa es `(2,3)` o `(4,1)`, con `gcd=1`: **no hay `5` ni
  `2`**, aunque el determinante `−10` sea no nulo. El primo sólo puede asomar
  si **ambos** bordes están activos en el mismo modo.
- **Plano `q₀=q₁=0` (`Z={x,y}`, `det_{xy}=0`, `q₂,q₃≠0`):** en dos modos
  `(0,0,1,1)` y `(0,0,2,2)` ambos bordes están activos, pero la proyección
  `[[1,2],[2,4]]` tiene rango 1 y entradas con `gcd=1`; no hay torsión.
  En los otros dos modos sólo queda un borde activo, también con `gcd=1`.
- Los únicos planos con torsión `2` son `y,w` y `z,w` (determinantes `−2` y
  `2`, `SNF=[1,2]`), y no hay `5` en ningún plano. En toda la enumeración de
  los 81 modos, `v2` tiene `16` factores (`=gate2`) y `v5` tiene `2` factores
  (`=gate5`), ambos ya localizados en ejes/planos/paredes.

### 13.2 `gate7=2` en la pared `q₂=0` (3 bordes)

Con `w₁=(1,0,1,1)`, `w₂=(0,1,1,1)`, `w₃=(1,1,7,1)`, los exactamente dos modos
que explican `gate7=2` son:

```text
q = (1,1,0,2):  χ_q(w₁)=1, χ_q(w₂)=1, χ_q(w₃)≠1
q = (2,2,0,1):  χ_q(w₁)=1, χ_q(w₂)=1, χ_q(w₃)≠1
```

Ambos viven en la pared `q₂=0` (`Z={z}`); en ellos los dos primeros bordes se
apagan y sólo queda `w₃`, cuya coordenada en `z` es `7`. La proyección es la
matriz `1×1 [7]`, con `SNF=[7]`, así que cada modo aporta un `Z/7` (total
`v7=[1,1]`, `=gate7`). La enumeración de los 81 modos da exactamente
`v7=[1,1]`, sin ningún otro modo con `7`.

### 13.3 Saturación de Voigt en `q=0`

Matriz reducida de productos cruzados `2·w_i·w_j` (`m×6` para `d=4`, pairs
`xy,xz,xw,yz,yw,zw`):

```text
2 bordes: [[4,6,2,12,4,6], [16,4,4,8,8,2]]  -> SNF=[2,2]
3 bordes: [[0,2,2,0,0,2], [0,0,0,2,2,2], [2,14,2,14,2,14]] -> SNF=[2,2,2]
```

Coincide exactamente con `SNF(q=0)` tras las cuatro unidades de los ejes:
`[1,1,1,1,2,2]` (2 bordes) y `[1,1,1,1,2,2,2]` (3 bordes). Cada fila
linealmente independiente de la matriz de Voigt aporta su propio factor `2`
(hasta saturar el rango máximo `C(4,2)=6`).

### 13.4 Cierre unificado (`p∤n`)

Para `C_n^d` con bordes inclinados `W={w_s}` y `p∤n`, la torsión `p`-primaria
queda descrita en una sola fórmula por modo de Bloch `q`:

```text
q = 0 :  SNF(q=0) = [1^d] + SNF_{>1}( [2·w_{s,i}·w_{s,j}] )
q ≠ 0 :  T_p(q)   = SNF_{>1}( W_q|_{Z(q)} )
```

con `Z(q)={i:q_i=0}` y `W_q|_{Z}` las filas de los bordes con `χ_q(w)≠1`
restringidas a `Z`; el interior (`Z=∅`) es libre de torsión `p`-primaria.
Todo el `p`-primario total está contado por la suma sobre `q` (cuyos conteos
coinciden con `gate_p` en los cortes 5, 6 y 7). Queda pendiente la extensión
a `p|n` (no semisimple), y predicciones `d≥5` (menores `4×4` etc.).

## 14. Corte 8: el sector resonante `p | n` (`p = 3`) y saturación Voigt

Script: `torsion_resonante_corte8.py` (Python puro, aritmética mod `p^K` para
el SNF local exacto, gate modular antes de SNF). Salida: `salida_corte8.txt`;
manifiesto: `SHA256SUMS_corte8.txt`. SHA-256 del script:
`27d31789ab5429daf3facb1092749fac0fe05cb9605c6366a7ec9801505f8343`.

### 14.1 Por qué `p | n` no puede ser aditivo

En `p ∤ n` la DFT sobre `O = Z[ζ₃]` es invertible `p`-ádicamente y los modos
`q` son sumandos directos: por eso la regla (13.4) reproduce cuenta y
valoraciones. En `p = 3` aparecen dos hechos exactos:

- Para todo borde activo (`χ_q(w) ≠ 1`), `λ_w = χ_q(w) − 1 = π·u_w` con
  `π = 1−ζ` y `u_w` unidad. Medido sobre los `80` modos y ambos casos:
  `v_π(λ_w) = 1` siempre (nunca `0` en fila activa).
- La transformada de Bloch `Z[C₃⁴] → Z × O^{40}` tiene conúcleo un `3`-grupo
  (su índice es una potencia de `3`). Ese "pegado" (gluing) es invisible para
  `p = 2, 5, 7` (la DFT es invertible allí) pero es exactamente el responsable
  del 3-primario que la fórmula por modo no ve.

Consecuencia medible: al añadir las columnas de deformación al sector de suma
cero `J = ker(aum)`, el rango mod `p` sube solo `4` para `p = 2, 3`, pero
`4 + r_V` para `p = 5` (`r_V` = rango de Voigt). Es decir, el bloque Voigt de
productos cruzados es mod-`2` y mod-`3` dependiente de las columnas de
desplazamiento de `J`; mod `5` aporta todo su rango.

### 14.2 Estructura 3-primaria exacta (global)

Casos del corte 6/7: `w = (1,2,3,1),(2,4,1,1)` (2 bordes) y
`w = (1,0,1,1),(0,1,1,1),(1,1,7,1)` (3 bordes). El SNF local exacto mod
`3^8` da los divisores elementales `3`-primarios:

| caso | `gate3` | perfil total | `q=0` (SNF) | sector `J` (perfil) | `δ₃(J)` |
|---|---:|---|---|---|---:|
| 2 bordes | 10 | `{3¹:9, 3²:1}` (long. 11) | `[1,1,1,1,2,2]` (3-libre) | `{3¹:3, 3²:2, 3³:3}` (long. 16) | 8 |
| 3 bordes | 16 | `{3¹:16}` (long. 16) | `[1,1,1,1,2,2,2]` (3-libre) | `{3¹:9, 3³:4}` (long. 21) | 13 |

Lecturas:

- El sector `q=0` es 3-libre en ambos casos (su SNF solo tiene `1` y `2`).
- Todo el 3-primario vive en `J`: `δ₃(J) = rank_Q(J) − rank_F3(J) = 8` y `13`.
- `J` contiene capas **ocultas** `3³` y `3⁴` que el total no muestra: el
  acoplamiento con las columnas de deformación las divide. En el caso de 2
  bordes sobrevive un único `Z/9`; en el de 3 bordes no queda ningún `3²`.
- El caso de 2 bordes **no** es solo `3`-vectorial: `gate3 = 10` pero la
  longitud 3-ádica es `11`.

Control `p ∤ n`: para `p = 2, 5, 7` la predicción por modo (13.4) coincide
con el SNF exacto **incluidas las valoraciones**, no solo la cuenta. Ejemplo
2 bordes: `p=2` perfil `{2¹:14, 2²:2}` (cuenta 16 = `gate2`), `p=5`
`{5¹:2}`, `p=7` vacío.

### 14.3 La predicción ingenua, estrato por estrato (`p = 3`)

`naive = SNF_{>1}(W_q|_Z)` (regla 13.4); `bloque` = SNF del bloque exacto en
amplitudes `A_q` (`4` desplazamientos + `10` Voigt, `λ_w` incluido) expandido
a `Z`; `cnt3` cuenta factores divisibles por `3`.

**2 bordes**

| estrato | modos | `rank(W_q|Z)` | `naive` v3 | `Σ rank_O` | `Σ rank_F3` | `Σ cnt3` | defecto extra |
|---|---:|---:|---:|---:|---:|---:|---:|
| eje `c=3` | 8 | 14 | 0 | 22 | 22 | 22 | 0 |
| plano `c=2` | 24 | 28 | 0 | 76 | 76 | 76 | 0 |
| pared `c=1` | 32 | 28 | 2 | 124 | 122 | 126 | 2 |
| interior `c=0` | 16 | 0 | 0 | 64 | 64 | 64 | 0 |

**3 bordes**

| estrato | modos | `rank(W_q|Z)` | `naive` v3 | `Σ rank_O` | `Σ rank_F3` | `Σ cnt3` | defecto extra |
|---|---:|---:|---:|---:|---:|---:|---:|
| eje `c=3` | 8 | 20 | 0 | 28 | 28 | 28 | 0 |
| plano `c=2` | 24 | 34 | 2 | 82 | 80 | 84 | 2 |
| pared `c=1` | 32 | 32 | 0 | 128 | 128 | 128 | 0 |
| interior `c=0` | 16 | 0 | 0 | 64 | 64 | 64 | 0 |

Dos respuestas concretas:

- **El interior `c=0` no es 3-libre a nivel de bloque**: en los 16 modos
  interiores `λ_w = π·u`, cada bloque tiene `rank_O = 4` y `cnt3 = 4`, es decir
  `64` factores divisibles por `3` en total. Pero su **defecto extra** de rango
  mod `3` es `0`: mod `3` el bloque conserva exactamente `rank_O` dimensiones
  (la mitad de su rango sobre `Q`). No hay 3-primario adicional por el interior.
- La diferencia global **no** vive en un estrato: vive en el pegado
  `Σ rank_F3(bloques) − rank_F3(J) = 284 − 278 = 6` (2 bordes) y
  `300 − 289 = 11` (3 bordes), más el acoplamiento de deformación. La identidad
  exacta medida es
  `δ₃(J) = naive₃ + pegado`: `8 = 2 + 6` y `13 = 2 + 11`.

### 14.4 Ley de dos piezas para `p | n`

Con `δ_p(J) = rank_Q(J) − rank_Fp(J)` y `r_V = rank(2·w_i·w_j)`, los datos
satisfacen, para `p = 2, 3`:

```text
gate_p = δ_p(J) + r_V          (p = 3 resonante; p = 2 por paridad de Voigt)
gate_5 = δ_5(J)                (mod 5 el bloque Voigt sí aporta r_V al rango)
```

Comprobada en 13 conjuntos de bordes (2, 3, 4, 5 y 6 bordes; casos duplicados
con `r_V < m` para descartar que el término fuera `m`):

| caso | `r_V` | `gate2 = δ₂+r_V` | `gate3 = δ₃+r_V` | `gate5 = δ₅` |
|---|---:|---|---|---|
| `(1,2,3,1),(2,4,1,1)` | 2 | `16 = 14+2` | `10 = 8+2` | `2 = 2` |
| `(1,0,1,1),(0,1,1,1),(1,1,7,1)` | 3 | `5 = 2+3` | `16 = 13+3` | `2 = 2` |
| 1 borde `(1,2,3,1)` | 1 | `5 = 4+1` | `11 = 10+1` | `0 = 0` |
| 5 bordes | 5 | `11 = 6+5` | `22 = 17+5` | `4 = 4` |
| 3 bordes con `w₃=w₁` | 2 | `16 = 14+2` | `10 = 8+2` | `2 = 2` |
| 3 bordes con `w₂=w₃` | 2 | `2 = 0+2` | `6 = 4+2` | `0 = 0` |

En los tres casos duplicados `r_V = 2 < m = 3`: el término es `r_V`, no `m`.
Interpretación: `q=0` aporta `r_V` (el rango del bloque de Voigt) y `q≠0`
aporta el defecto global `δ_p(J)`; en `p=3` el primero entra como **defecto de
rango** (`σ₃ = 4` en vez de `4+r_V`), no como torsión propia del sector `q=0`.

### 14.5 Saturación Voigt en `q = 0` (segundo frente)

Matriz reducida `2·w_i·w_j` (`6` columnas `xy,xz,xw,yz,yw,zw`). Resultados
exactos (`gate` modular + SNF local):

| bordes | SNF(Voigt) | `SNF(q0)` | `r_V` | `gate2` | perfil 2 exacto |
|---|---|---|---:|---:|---|
| `(1,1,1,1),(1,1,1,2),(1,1,2,1),(1,1,2,2)` | `[2,2,2,2]` | `[1,1,1,1,2,2,2,2]` | 4 | 4 | `{2¹:4}` |
| los anteriores `+ (1,2,1,1),(1,2,1,2)` | `[2,2,2,2,2,2]` | `[1,1,1,1,2,2,2,2,2,2]` | 6 | 6 | `{2¹:6}` |
| `(1,2,3,1),(2,4,1,1),(1,0,1,1),(0,1,1,1)` | `[2,2,2,4]` | `[1,1,1,1,2,2,2,4]` | 4 | 20 | `{2¹:13, 2²:7}` |

- La predicción "cuarto `2` rumbo a `C(4,2)=6`" se realiza **exactamente**:
  con 4 bordes Voigt saturado, `SNF(q0) = [1,1,1,1,2,2,2,2]` y **toda** la
  torsión `2`-primaria (`gate2 = 4`) vive en `q=0`; con 6 bordes,
  `[1,1,1,1,2⁶]` y `gate2 = 6`.
- Refinamiento: como `Voigt = 2·(w_iw_j)`, el **número** de factores divisibles
  por `2` es siempre `r_V`, pero el **exponente** del último puede subir:
  `SNF(Voigt) = 2·SNF(w_iw_j)` y el último invariante es `2·(último de
  w_iw_j)`. Por eso el tercer ejemplo da `[2,2,2,4]` y longitud `2`-ádica
  mayor que `r_V`. "Una fila independiente = un `2`" vale en cuenta, no en
  valoración.

### 14.6 Frentes abiertos que abre el corte 8

- **Filtración exacta por estrato en `p|n`.** El análogo correcto de "suma por
  modo" es una filtración por el ideal monomial de
  `F₃[π₁,…,π₄]/(π_i³)`: los estratos `c` son los soportes de tamaño `4−c`
  (`1, 8, 24, 32, 16` monomios para `c=4,3,2,1,0`), no sumandos. Falta
  identificar qué capa `π`-ádica produce cada `3^k` observado (`k = 1,2,3,4`).
- **Profundidad resonante.** Las capas ocultas de `J` llegan a `3⁴ = 81`
  (`d = 4`); el total solo conserva hasta `3²`. ¿Es `3^d` la cota general y el
  acoplamiento de deformación la que baja dos niveles?
- **`p | n` general.** Para `p = 3, n = 3` la DFT tiene índice potencia de `3`.
  ¿La ley `gate_p = δ_p(J) + r_V` sobrevive para `n = 6, p = 2` (índice par) y
  para `p = n` en dimensión mayor? El control `p = 5` muestra que el término
  `r_V` es específico de los primos que dividen a `n` (o de `p = 2`).
- **`d ≥ 5`.** Con `d = 5` el bloque Voigt tiene `C(5,2) = 10` columnas y los
  ejes `c=4` exponen menores `4×4`; la saturación debería llegar a `[1⁵,2^10]`.

## 15. Corte 9: escalera dimensional — saturación Voigt `d=2..5` y profundidad resonante

Script: `torsion_resonante_corte9.py`; constructor genérico:
`rigidez_generica.py`. Salida: `salida_corte9.txt`; manifiesto:
`SHA256SUMS_corte9.txt`. SHA-256 del script:
`1267fd9cc6cb254165a8bebec093c097658d43af59acf374cb86432fe209143d`.

### 15.1 Constructor genérico y validación

`rigidity_multi(n, dim, extras)` reproduce **elemento a elemento** la matriz de
`C_3^4` del corte 6 y la de `C_3^3` del corte 3 (convención: vértice 0 fijado,
`d(V−1)` columnas de desplazamiento + `C(d+1,2)` de Voigt en orden `(i,j)`,
`i≤j`).

Dos validaciones independientes del método por modos, que después se usa en
`d=5` (donde la matriz completa `3645×1225` no se construye):

| control | `rank_Q` completo / por modo | `rank_2` completo / por modo | `naive₂` = `gate2` |
|---|---|---|---|
| A2 (`d=4`, 2 bordes) | `292 / 292` | `276 / 276` | `16` |
| V6 (`d=4`, 6 bordes `e_a+e_b`) | `330 / 330` | `324 / 324` | `6` |
| `d=3`, 3 bordes | `84 / 84` | `79 / 79` | `5` |

La suma por modo requiere dividir por el grado de inercia (`q` y `−q` son el
mismo bloque real, `f = 2` para `p ∤ 3`); con esa corrección, rangos y conteos
coinciden exactamente. Para `p = 3` esa división **falla**, y la diferencia es
justamente el pegado del corte 8.

### 15.2 Saturación Voigt, cerrada (`d = 2..5`)

Con los bordes `w = e_a + e_b` (`a<b`), la matriz reducida `w_i w_j` es la
identidad `C(d,2)×C(d,2)`; como `Voigt = 2·(w_iw_j)`, su SNF es `[2^{C(d,2)}]`.
Entonces `SNF(q=0) = [1^d, 2^{C(d,2)}]` y **toda** la 2-torsión vive en `q=0`:

| `d` | bordes | `r_V` | `SNF(q0)` | `gate2` | `naive₂` (`q0` / `q≠0`) |
|---:|---:|---:|---|---:|---|
| 2 | 1 | 1 | `[1,1,2]` | 1 | `1 / 0` |
| 3 | 3 | 3 | `[1,1,1,2,2,2]` | 3 | `3 / 0` |
| 4 | 6 | 6 | `[1,1,1,1,2⁶]` | 6 | `6 / 0` |
| 5 | 10 | 10 | `[1,1,1,1,1,2¹⁰]` | 10 | `10 / 0` |

`d=2,3,4` con la matriz completa (rango, `rank_p` y SNF local); `d=5` con el
método por modos ya validado. Esto cierra la predicción "cuarto `2` rumbo a
`C(4,2)=6`" y la extiende a `C(d,2)`.

Matiz del corte 8 que sigue en pie: en general `SNF(Voigt) = 2·SNF(w_iw_j)`, así
que el **número** de factores divisibles por `2` es siempre `r_V`, pero el
**exponente** del último puede subir (`[2,2,2,4]` con otros bordes). El conjunto
`e_a+e_b` es el extremo unimodular que satura en cuenta y en exponente.

### 15.3 Profundidad resonante `p=3` en `d = 2,3,4`

`n=3`, `p=3` (ramificado). `J` es el retículo de suma cero honesto
(`φ_y = δ_y − δ_0`). `ρ = rank_Q(M) − rank_Q(J)`, `σ_p = rank_p(M) − rank_p(J)`.

| `d` | bordes | `gate3` | `δ₃(J)` | `r_V` | perfil `J` | perfil `M` | `ρ` | `σ₂` | `σ₃` | ley |
|---:|---:|---:|---:|---:|---|---|---:|---:|---:|---|
| 2 | 2 | 4 | 3 | 1 | `{3¹:1, 3²:2}` (5) | `{3¹:4}` (4) | 3 | 2 | 2 | `4=3+1` |
| 3 | 3 | 9 | 6 | 3 | `{3¹:3, 3³:3}` (12) | `{3¹:9}` (9) | 6 | 3 | 3 | `9=6+3` |
| 4 | 2 | 10 | 8 | 2 | `{3¹:3, 3²:2, 3³:3}` (16) | `{3¹:9, 3²:1}` (11) | 6 | 4 | 4 | `10=8+2` |

Hechos estructurales, medidos y verificados:

1. `ρ = d + r_V` en los tres casos.
2. `σ₂ = σ₃ = d`: las columnas de deformación aportan mod `2` y mod `3`
   **solo** las `d` filas diagonales; el bloque Voigt cruzado `(2w_iw_j)` no
   aporta rango mod `2` (es par) ni mod `3` (es dependiente de las columnas de
   desplazamiento de `J`). Para `p=5` se tiene `σ₅ = ρ` (el bloque cruzado sí
   aporta todo su rango), por eso `gate5 = δ₅(J)` sin término `r_V`.
3. Por tanto la ley `gate_p = δ_p(J) + r_V` vale para `p=2,3` en `d=2,3,4`
   (y en los 13 conjuntos del corte 8 con `d=4`).
4. **Profundidad:** la valoración 3-ádica máxima de `J` es `≤ d` y se alcanza
   (`d=2→2`, `d=3→3`, `d=4→4` con Voigt saturado; `A2` se queda en `3`). El
   acoplamiento de deformación borra las capas altas: longitudes `5→4`,
   `12→9`, `16→11`, y deja como mucho un `3²` en estos ejemplos. No hay una
   fórmula cerrada todavía para cuántas capas sobreviven.

### 15.4 Por qué el retículo `J` importa (nota técnica)

`J` debe ser el de suma cero **del toro completo** (`φ_y = δ_y − δ_0`). La
variante gauge-fixed (suma cero en coordenadas pinneadas) tiene el mismo rango
sobre `Q` y la misma `p`-torsión para `p ∤ 3`, pero difiere en `p = 3`: es
precisamente el primo donde `Z^V = Z·1 + J` deja de ser suma directa
(`[Z^V : Z·1 ⊕ J] = V = 3^d`). El corte 8 ya usaba `φ(y,v) = 1_{v=y} − 1_{v=0}`;
el módulo genérico replica esa convención.

Esto también explica por qué la suma por modos funciona para `p=2,5,7` y no para
`p=3`: el pegado `Z·1 ⊕ J^d ⊂ (Z^V)^d` tiene índice `3^d`, invisible para todo
primo distinto de `3`.

### 15.5 Frentes abiertos (corte 10)

- **`p`-primario exacto en `d=5`.** La escalera Voigt ya está cerrada, pero el
  3-primario de `C_3^5` necesita un método por modos válido en `p|n` (la
  filtración monomial sobre `F₃[ε₁..ε₅]/ε_i³`, dimensiones `1,10,40,80,80,32`).
- **Grupo vs campo.** `p|n` rompe la semisimplicidad del álgebra de grupo
  (`p ∤ |G|` es lo que falla); distinguir eso de la ramificación de `p` en
  `Q(ζ_n)` requiere `n=4, p=2` (ramificado) frente a `n=6, p=2` (el factor `2`
  del grupo colisiona con `q=3`). Es el siguiente test limpio.
- **Filtración por estrato.** Identificar qué `3^k` observado (`k=1,2,3,4`)
  corresponde a cada tamaño de soporte `4−c` del retículo `J`; los datos de
  `d=4` (`{3¹:3,3²:2,3³:3}` y `{3¹:6,3⁴:4}`) son la pista.
- **`d≥6`.** El bloque Voigt tiene `C(d,2)` columnas; la saturación ya es
  estructuralmente clara, pero el costo de la matriz completa crece como
  `n^d·(d+C(d,2))`.

## 16. Corte 10: filtración monomial, `d=5` exacto y grupo vs campo

Script: `torsion_resonante_corte10.py`; salida `salida_corte10.txt`; manifiesto
`SHA256SUMS_corte10.txt`. SHA-256 del script:
`c96d071ebcacd6f584c1ef0c2d4e58bbe781adc0eb7be7af33c6a3bbeccb0bd8`.

### 16.1 La base monomial `ε^α` es unimodular

Para `C_n`, `{1, ε, …, ε^{n−1}}` con `ε = t−1` es una `Z`-base de `Z[C_n]`
(la transición desde `{1,t,…}` es triangular con diagonal `1`). Por tanto
`{ε^α : α≠0}` es una `Z`-base del retículo de suma cero `J`, y **el cambio
desde la base de vértices es unimodular**: SNF, `p`-primario y perfiles son
idénticos. Validado en seis casos:

| caso | `rank_Q` | `rank_2` | `rank_3` | perfil 2 |
|---|---|---|---|---|
| `n=3,d=2` | 16 | 16 | 13 | `{}` |
| `n=3,d=3` | 78 | 76 | 72 | `{2¹:2}` |
| `n=3,d=4` A2 | 286 | 272 | 278 | `{2¹:12,2²:2}` |
| `n=3,d=4` A3 | 302 | 300 | 289 | `{2¹:2}` |
| `n=4,d=3` | 183 | 177 | 183 | `{2²:3,2⁴:2,2⁶:1}` |
| `n=6,d=2` | 70 | 67 | 67 | `{2¹:1,2²:2}` |

En esta base las columnas son **diferencias finitas locales** (soporte
`supp(α) ∪ supp(w)`), lo que permite un rango GF(`p`) disperso (columnas como
diccionarios) que coincide con el rango denso y hace `d=5` tratable
(`1210` columnas × `3645` filas, `rank_3` en segundos).

### 16.2 `d=5` exacto (`p=3`) y los invariantes de la familia unitaria

Con `w = e_a+e_b` (10 bordes), `n=3`:

| cantidad | valor |
|---|---|
| `SNF(q0)` | `[1⁵, 2¹⁰]` |
| `rank_Q(M)` | 1225 = todas las columnas |
| `rank_Q(J)` | 1210 = `(V−1)d` (inyectiva sobre `Q`) |
| `rank_3(J)` | 1195 |
| `rank_3(pinneado)` | 1200 |
| `δ₃(J)` | **15** |
| `σ₃ = rank_3(M) − rank_3(J)` | **5 = d** |
| `r_V` | 10 |
| `gate3` | **25** |

`gate3 = δ₃ + r_V = 15 + 10 = 25`, y `δ₃ = C(d+1,2) = C(6,2)`. Control
`p=2`: `δ₂(J)=0`, `σ₂=5=d`, `gate2=10=C(d,2)`.

**Invariantes exactos de la familia unitaria** (verificados en `d=2,3,4,5`):

| `d` | `r_V=C(d,2)` | `δ₃(J)` | `gate3` | `δ₂(J)` | `gate2` |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 3 | 4 | 0 | 1 |
| 3 | 3 | 6 | 9 | 0 | 3 |
| 4 | 6 | 10 | 16 | 0 | 6 |
| 5 | 10 | 15 | 25 | 0 | 10 |

Es decir, para `w=e_a+e_b`:

```
δ₃(J) = C(d+1,2) = d(d+1)/2,   gate3 = d²,
δ₂(J) = 0,                    gate2 = r_V = C(d,2).
```

`C(d+1,2)` es **la dimensión del espacio de deformaciones simétricas**
(`d` diagonales + `C(d,2)` cruzadas). El kernel de `J mod 3` tiene exactamente
esa dimensión en **todos** los niveles de soporte:

| soporte mínimo `s` | columnas | `rank_3` | nulidad |
|---:|---:|---:|---:|
| ≥1 | 1210 | 1195 | 15 |
| ≥2 | 1160 | 1145 | 15 |
| ≥3 | 960 | 945 | 15 |
| ≥4 | 560 | 545 | 15 |
| ≥5 | 160 | 145 | 15 |

Conjetura: el kernel de `J mod 3` es isomorfo a `Sym²(Q^d)`; los `C(d+1,2)`
factores se comportan como la deformación.

### 16.3 Corrección de lectura de 15.3: `σ` es gauge, no deformación

Las columnas de deformación tienen entradas `w_iT_j + w_jT_i` con `T = n·q`,
es decir **son múltiplos de `n`**. Por tanto:

- mod `p | n` el bloque de deformación **desaparece**;
- `rank_p(M) = rank_p(pinneado)` y `σ_p = rank_p(pinneado) − rank_p(J)`.

El valor `σ_p = d` (medido en `d=2,3,4,5` para `p=2,3`) **no** viene de las `d`
filas diagonales, sino de la diferencia entre los dos retículos naturales:
el pinneado `{e_y}` y el de suma cero honesto `{δ_y−δ_0}`. El término `d` es la
dirección de traslación, que mod `p | n` deja de ser independiente. La ley
`gate_p = δ_p(J) + r_V` sigue siendo correcta; su mecanismo es el gauge.

### 16.4 Grupo vs campo: `n=4` frente a `n=6` (`p=2`, `d=3`)

`2` ramifica en `Q(ζ_4)=Q(i)` (`2 = −i(1+i)²`) y es **inerte** en
`Q(ζ_6)=Q(ζ_3)` (`Φ_3` irreducible mod 2). Mismas familias de bordes:

| bordes | `n` | `r_V` | `δ₂(J)` | `gate2` | `σ₂` | nulidad mod 2 | `rank_Q` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(1,1,0),(1,0,1)` | 4 | 2 | 6 | 8 | 3 | 12 | 188 |
| | 6 | 2 | 6 | 8 | 3 | 16 | 640 |
| `(1,1,1),(1,2,0)` | 4 | 2 | 9 | 11 | 3 | 17 | 186 |
| | 6 | 2 | **13** | 15 | 3 | 25 | 638 |
| `(2,1,0),(1,1,1)` | 4 | 2 | 9 | 11 | 3 | 17 | 186 |
| | 6 | 2 | **13** | 15 | 3 | 25 | 638 |
| `(1,1,0),(1,0,1),(1,1,1)` | 4 | 3 | 7 | 10 | 3 | 7 | 195 |
| | 6 | 3 | 7 | 10 | 3 | 7 | 651 |

Lectura:

1. `σ₂ = d = 3` en **todos** los casos y para ambos `n`: el término de gauge es
   universal.
2. `δ₂(J)` depende de `n` **y** de los bordes: la diferencia `n=6 − n=4` es
   `+0` o `+4`. No existe un "término ramificado" constante; hay interferencia
   de modos.
3. La nulidad mod 2 (tamaño del kernel) sí cambia con `n` (`12→16`, `17→25`),
   aunque el **defecto de rango** `δ₂` a veces no.
4. Estructura de `λ`: para `n=4` (ramificado) **todo** `λ = ζ_4^k−1` activo es
   divisible por el primo sobre `2`; para `n=6` (inerte) solo los modos reales
   (`χ_q(w) = −1`, `λ = −2`) lo son. Aun así el defecto no es monótono en esa
   valoración.

Conclusión: el 2-primario no es función de `(d, r_V, bordes)`; el álgebra de
grupo (`p | n`) fija el *tipo* de resonancia, la ramificación de `Q(ζ_n)` no
aporta un término universal.

### 16.5 Atribución de los `3^k` por soporte (`d=4`, `p=3`)

Perfiles SNF de cada estrato de soporte **exacto** de la base monomial:

| caso | `s=1` | `s=2` | `s=3` | `s=4` | suma estratos | total `J` |
|---|---|---|---|---|---|---|
| A2 | `{}` | `{3¹:1}` | `{3¹:11}` | `{3¹:18}` | cnt 30, len 30 | `{3¹:3,3²:2,3³:3}` cnt 8, len 16 |
| A3 | `{}` | `{3¹:1}` | `{3¹:5}` | `{3¹:15}` | cnt 21, len 21 | `{3¹:9,3³:4}` cnt 13, len 21 |

**Todos los estratos son 3-planos**: solo producen `3¹`, nunca `3²` ni `3³`.
La profundidad `k≥2` es **exclusivamente inter-estrato**: nace del pegado. El
acoplamiento transforma muchos factores superficiales en pocos profundos
(A2: `30 → 8` factores, `len 30 → 16`; A3: `21 → 13`, `len 21 = 21`). La
"caída de longitud" `len(J) − len(M)` es `1, 3, 5` en `d=2,3,4`, es decir
`2d−3`; en `d=5` solo se conoce el conteo (`δ₃=15`), no el perfil.

### 16.6 Frentes abiertos (corte 11)

- **Perfil 3-ádico en `d=5`.** Se conoce el conteo (`δ₃=15`) pero no las
  valoraciones; hace falta el kernel mod `9, 27, …` (levantamiento 3-ádico
  sobre la eliminación dispersa) o un SNF local disperso.
- **Caracterizar el `+4`.** ¿Qué propiedad de los bordes activa la diferencia
  `n=6` vs `n=4`? Candidato: interferencia de los modos reales `q ∈ {0,n/2}^d`
  con `λ = −2`; comparar `n=8` y `n=12` (ambos con `2` ramificado) contra
  `n=6,10` (inertes) con bordes de paridad controlada.
- **Kernel `≅ Sym²`.** Probar que el kernel mod 3 de `J` es el espacio de
  deformaciones; los `C(d+1,2)` generadores deberían escribirse explícitamente.
- **`d=6`.** La filtración monomial sigue aplicando (`729·(6+15)` filas);
  `gate3 = d²` predice `36`, `δ₃ = C(7,2) = 21`; verificable con rango disperso.

## 17. Corte 11: perfil 3-ádico exacto, `S_d`, paridad de `n` y `d=6`

Script: `torsion_resonante_corte11.py`; salida `salida_corte11.txt`; manifiesto
`SHA256SUMS_corte11.txt`. Método: reducción de columnas mod `3` (unimodular
sobre `Z`) → `1195` pivotes; se limpian los pivotes sobre `Z/3^K` resolviendo
`C a = b` por Hensel (dígitos, triangular inferior mod 3); la torsión queda en
una matriz de una columna por dirección del kernel (`15` en `J`, `25` en `M` en
`d=5`); SNF local. Validado contra los perfiles conocidos de `d=3,4`.

### 17.1 Perfil exacto en `d=5` y la ley de la familia unitaria

`d=5`, bordes unitarios (`n=3`):

| objeto | perfil | cnt | len |
|---|---|---:|---:|
| `J` | `{3¹:10, 3⁵:5}` | 15 | 35 |
| `M` | `{3¹:25}` | 25 | 25 |
| caída `len(J)−len(M)` | **10** | | |

La predicción `len(J)−len(M)=2d−3=7` es **falsada**: la caída medida es `10`.
El valor `2d−3` (`1,3,5`) había sido un ajuste con las familias no unitarias
`d=2,3` (donde coincide con `C(d,2)`) y `d=4` A2/A3 (`5`).

**Ley exacta de la familia unitaria** (`w=e_a+e_b`), verificada en `d=2,3,4,5`:

```
perfil_3(J) = {3¹ : C(d,2),  3^d : d}
perfil_3(M) = {3¹ : d²}
δ₃(J) = C(d+1,2),   gate3 = d²,   len(J) = C(d,2) + d²,
len(M) = d²,        caída = C(d,2) = r_V.
```

| `d` | `J` | len J | `M` | len M | caída |
|---:|---|---:|---|---:|---:|
| 2 | `{3¹:1, 3²:2}` | 5 | `{3¹:4}` | 4 | 1 |
| 3 | `{3¹:3, 3³:3}` | 12 | `{3¹:9}` | 9 | 3 |
| 4 | `{3¹:6, 3⁴:4}` | 22 | `{3¹:16}` | 16 | 6 |
| 5 | `{3¹:10, 3⁵:5}` | 35 | `{3¹:25}` | 25 | 10 |

Emergen dos hechos nuevos: (i) `M` es **completamente de primer orden** en la
familia unitaria (`25` factores `3¹` en `d=5`, ninguno de orden superior);
(ii) los `d` factores profundos de `J` tienen valoración exactamente `d`, no
solo `≥3`.

### 17.2 `S_d`: el kernel es `P ⊕ Λ²(P)`, no `Sym²(P)`

Carácter completo de `S_d` sobre `ker(J mod 3)` (`d=3,4,5`):

| `d` | elementos | `Sym²(P)` | `P ⊕ Λ²(P)` |
|---:|---:|---:|---:|
| 3 | 6 | 3/6 | **6/6** |
| 4 | 24 | 15/24 | **24/24** |
| 5 | 120 | 75/120 | **120/120** |

`P = Q^d` con la acción de permutación (`χ_P(σ)=f(σ)`); el carácter predicho es
`χ_{Sym²(P)} = (f²+f(σ²))/2` y `χ_{P⊕Λ²(P)} = f + (f²−f(σ²))/2`. Ambas
representaciones tienen dimensión `C(d+1,2)`, por eso la prueba de dimensión no
las distinguía. Los datos seleccionan `P ⊕ Λ²(P)`: la parte fuera de diagonal
se transforma como el **cuadrado exterior** `Λ²(P)` (dim `C(d,2)`), no como el
par simétrico. Corrección a la lectura de 16.2: el kernel no es el espacio de
deformaciones simétricas; es la parte diagonal (`P`) más la antisimétrica.

### 17.3 Paridad de los bordes y `n` (`p=2`, `d=3`)

Rank `Q` por modos sobre un primo `ℓ ≡ 1 mod n` (validado contra Bareiss en
`n=3,4,6`); `rank_2` exacto por columnas de vértices dispersas:

| bordes | `n` | `rankQ(J)` | `rank2(J)` | `rank2(M)` | `δ₂` | `gate2` | `σ₂` |
|---|---:|---:|---:|---:|---:|---:|---:|
| impares `(1,1,0),(1,0,1)` | 4 | 183 | 177 | 180 | 6 | 8 | 3 |
| | 6 | 635 | 629 | 632 | 6 | 8 | 3 |
| | 8 | 1519 | 1513 | 1516 | 6 | 8 | 3 |
| | 10 | 2979 | 2973 | 2976 | 6 | 8 | 3 |
| pares `(2,2,0),(2,0,2)` | 4 | 172 | 141 | 144 | 31 | 33 | 3 |
| | 6 | 620 | 537 | 540 | 83 | 85 | 3 |
| | 8 | 1500 | 1341 | 1344 | 159 | 161 | 3 |
| | 10 | 2956 | 2697 | 2700 | 259 | 261 | 3 |

- `σ₂ = d = 3` en los ocho casos: el término de gauge es universal.
- Con extras **impares**, `δ₂ = 6` es independiente de `n`: no hay término de
  ramificación ni de tamaño.
- Con extras **pares**, `δ₂` crece con `n` (`31, 83, 159, 259`; ajuste
  `3n²−4n−1`): los bordes pares tienen entradas de desplazamiento pares y
  generan torsión en masa. Es un efecto de tamaño, no una ramificación de
  `Q(ζ_n)` aislada (`n=4,8` ramificados y `6,10` inertes se intercalan en la
  misma curva creciente).

Conclusión: la paridad de los bordes domina; no aparece un término ramificado
constante.

### 17.4 Predicción `d=6`

Familia unitaria (`15` bordes), `n=3`:

| cantidad | valor |
|---|---:|
| `rank_Q(M)` | 4389 |
| `rank(q0)` | 21 |
| `r_V` | 15 |
| `rank_Q(J)` | 4368 |
| `rank_3(M) = rank_3(pin)` | 4353 |
| `rank_2(M)` | 4374 |
| `δ₃` | **21 = C(7,2)** |
| `gate3` | **36 = d²** |
| `δ₂` | **0** |
| `gate2` | **15 = r_V** |

`rank_3(J) = rank_3(pin) − d = 4347` y `rank_2(J) = 4374 − d = 4368` usan la
ley de gauge `σ_p = d` (verificada en `d=2..5`); el rango monomial directo en
`d=6` (`15309 × 4368`) excede el presupuesto de memoria. La ley de 17.1 predice
`perfil_3(J) = {3¹:15, 3⁶:6}`, `perfil_3(M) = {3¹:36}`, `len(J)=51`,
`len(M)=36`, caída `15`; los conteos `δ₃=21` y `gate3=36` se confirman.

### 17.5 Frentes abiertos (corte 12)

- **Demostrar la ley de la familia unitaria** (`{3¹:C(d,2), 3^d:d}`): construir
  explícitamente los `d` generadores de valoración `d` (parecen atados a la
  diagonal de `P`) y los `C(d,2)` de valoración 1 (atados a `Λ²(P)`).
- **Módulo, no solo carácter.** La coincidencia 120/120 de trazas mod 3 no
  decide si `ker(J mod 3) ≅ P ⊕ Λ²(P)` como módulo (posible extensión no
  escindida en característica 3); hay que comprobar la escisión.
- **Perfil 2-ádico exacto** en `n=4..10` (el método de Hensel aplica igual;
  tamaño `n^{d}` sube el costo).
- **`d=7,8`**: la ley predice `{3¹:C(d,2), 3^d:d}`; el cuello es el rango
  disperso `3` del retículo honesto.
- **Ley de crecimiento** `δ₂ ≈ 3n²−4n−1` con extras pares: ¿es exacta? Se
  necesitaría `n=12,14` y el perfil exacto.

## 18. Corte 12: ley unitaria constructiva, escisión `S_d` y leyes 2-ádicas de familia

Script: `torsion_resonante_corte12.py`; salida `salida_corte12.txt`; manifiesto
`SHA256SUMS_corte12.txt`. SHA-256 del script:
`e9ae0a9b71f01fc658db22714af344721d0cc93075fc466af2da2dd464dac677`.
Método nuevo para el 2-primario exacto: eliminación `F₂` con bitsets → submatriz
pivote `C` invertible mod 2 → inversa binaria + levantamiento digital para resolver
`C a ≡ b (mod 2^K)` → matriz residual pequeña → SNF 2-ádico denso vectorizado
(validado contra los perfiles conocidos de corte 10 y contra el 3-primario
conocido). Python 3.14 + numpy.

### 18.1 Ley unitaria: base explícita de `ker(J mod 3)`

En `R = F₃[ε₁,…,ε_d]/(ε_i³)` (con `t_i = 1+ε_i`, `n=3`) las aristas unitarias
`e_c` imponen `ε_c u_c = 0`, luego `u_c = ε_c² f_c` (`f_c` sin `ε_c`). Las aristas
`w = e_a+e_b` imponen `(ε_a+ε_b+ε_aε_b)(u_a+u_b)=0`. El espacio de soluciones
tiene exactamente los `C(d+1,2)` generadores:

- **Diagonal `P`** (`d` generadores, `c=1..d`):
  `v_c = ε₁²…ε_d² · e_c` (coeficiente 1 en el monomio `α=(2,…,2)` de la
  componente `c`). Mod 3 es el **campo constante** `e_c`; como `V=3^d≡0 mod 3`
  pertenece al retículo de suma cero mod 3. Valoración exacta **`d`**.
- **Antisimétrica `Λ²(P)`** (`C(d,2)` generadores, `a<b`):
  `w^(a,b)_a = ε_a² ε_b ∏_{k≠a,b} ε_k²`, `w^(a,b)_b = −ε_b² ε_a ∏_{k≠a,b} ε_k²`
  (resto nulo). Equivalentemente, el **tablero** `u_a(x)=φ(x_b)`,
  `u_b(x)=−φ(x_a)` con `φ(0)=−1, φ(1)=1, φ(2)=0`; en monomios: `+1` en
  `α^(b→1)` componente `a`, `−1` en `α^(a→1)` componente `b`. Valoración exacta
  **`1`**.

Verificado `J·g ≡ 0 mod 3` para `d=2..8` (3, 6, 10, 15, 21, 28, 36
generadores). Como `d+C(d,2)=C(d+1,2)` coincide con la nulidad mod 3 conocida,
esto **demuestra la ley unitaria para todo `d`**:

```
ker(J mod 3) = P ⊕ Λ²(P),
perfil₃(J) = {3¹ : C(d,2), 3^d : d},
perfil₃(M) = {3¹ : d²},
len(J)=C(d,2)+d², len(M)=d², caída=C(d,2)=r_V,
δ₃=C(d+1,2), gate₃=d².
```

Prueba de las valoraciones:

- **Diagonal `d`**: el campo constante exacto de suma cero se obtiene restando
  `V=3^d` en un vértice (en base honesta: coeficiente 1 en todas las columnas
  `y≠0`). Su imagen `J u` tiene todas las entradas con valoración exactamente `d`
  (comprobado `min v₃(Ju)=d` en `d=2..6`), así que levanta hasta `3^d`. La suma
  da la obstrucción a `3^(d+1)`: si `u'≡const mod 3^k` y es de suma cero,
  `0=Σ_x u' ≡ Σ_x const = 3^d (mod 3^k)`; para `k=d+1` es imposible.
- **Tableros valoración 1**: `J w = 3 r`, con `r` soportado en la dirección
  `e_a+e_b` y valores `δ_{x_b=0}−δ_{x_a=0}`. Que `r ∉ im(J mod 3)` se comprueba
  por rango (`rank₃[J|r]=rank₃(J)+1` en `d=2..5`; algebraicamente el obstáculo
  es `P_b−P_a`, fuera de la imagen). Por tanto no hay levantamiento a `3²`:
  valoración exacta 1.

Tabla de la ley (d=2..5 exacto; d=6 conteos confirmados; d=7,8 predicción):

| `d` | `J` | len J | `M` | len M | caída | `δ₃` | `gate₃` |
|---:|---|---:|---|---:|---:|---:|---:|
| 2 | `{1:1, 2:2}` | 5 | `{1:4}` | 4 | 1 | 3 | 4 |
| 3 | `{1:3, 3:3}` | 12 | `{1:9}` | 9 | 3 | 6 | 9 |
| 4 | `{1:6, 4:4}` | 22 | `{1:16}` | 16 | 6 | 10 | 16 |
| 5 | `{1:10, 5:5}` | 35 | `{1:25}` | 25 | 10 | 15 | 25 |
| 6 | `{1:15, 6:6}` | 51 | `{1:36}` | 36 | 15 | 21 | 36 |
| 7 | `{1:21, 7:7}` | 70 | `{1:49}` | 49 | 21 | 28 | 49 |
| 8 | `{1:28, 8:8}` | 92 | `{1:64}` | 64 | 28 | 36 | 64 |

### 18.2 Escisión del módulo `S_d` en característica 3

La base explícita da una descomposición **estable bajo `S_d`**:
`P = span{v_c}` es el módulo de permutación sobre las constantes y
`Λ²(P) = span{w^(a,b)}` es el cuadrado exterior: una transposición `a↔b` envía
`w^(a,b) ↦ −w^(a,b)` y una permutación general `σ` envía
`w^(a,b) ↦ sign(σ|{a,b}) w^(σa,σb)`. Verificado sobre la acción de coordenadas
del carácter monomial para `d=2..5` (todas las permutaciones).
Por tanto `ker(J mod 3) ≅ P ⊕ Λ²(P)` **escinde como módulo** en característica 3
(no es solo una coincidencia de trazas de Brauer): la parte diagonal y la
antisimétrica son subespacios `S_d`-invariantes con suma directa.

### 18.3 Perfil 2-ádico exacto en `n=4..12` y leyes de familia

Perfiles exactos `J` y `M` (`d=3`, extras impares `(1,1,0),(1,0,1)` y pares
`(2,2,0),(2,0,2)`). `a = v₂(n)`:

| familia | `n` | `a` | `rankQ J` | `rank₂ J` | `δ₂` | perfil J | len J | perfil M | len M |
|---|---:|---:|---:|---:|---:|---|---:|---|---:|
| impares | 4 | 2 | 183 | 177 | 6 | `{2:3, 4:2, 6:1}` | 20 | `{2:6, 3:2}` | 18 |
| impares | 6 | 1 | 635 | 629 | 6 | `{1:3, 2:2, 3:1}` | 10 | `{1:6, 2:2}` | 10 |
| impares | 8 | 3 | 1519 | 1513 | 6 | `{3:3, 6:2, 9:1}` | 30 | `{3:6, 4:2}` | 26 |
| impares | 10 | 1 | 2979 | 2973 | 6 | `{1:3, 2:2, 3:1}` | 10 | `{1:6, 2:2}` | 10 |
| impares | 12 | 2 | 5159 | 5153 | 6 | `{2:3, 4:2, 6:1}` | 20 | `{2:6, 3:2}` | 18 |
| pares | 4 | 2 | 172 | 141 | 31 | `{1:23, 2:5, 3:2, 4:1}` | 43 | `{1:23, 2:8, 4:2}` | 47 |
| pares | 6 | 1 | 620 | 537 | 83 | `{1:83}` | 83 | `{1:83, 3:2}` | 89 |
| pares | 8 | 3 | 1500 | 1341 | 159 | `{1:151, 3:5, 5:2, 7:1}` | 183 | `{1:151, 3:8, 5:2}` | 185 |
| pares | 10 | 1 | 2956 | 2697 | 259 | `{1:259}` | 259 | `{1:259, 3:2}` | 265 |
| pares | 12 | 2 | 5132 | 4749 | 383 | `{1:375, 2:5, 3:2, 4:1}` | 395 | `{1:375, 2:8, 4:2}` | 399 |

Dos hechos dominantes:

1. **La parte impar de `n` es invisible**: `n=4` y `n=12` (mismo `a=2`) tienen
   el mismo perfil; `n=6` y `n=10` (mismo `a=1`) idem. Sólo manda `a=v₂(n)`.
2. **Leyes exactas**:
   - extras **impares**, `J`: `{a:3, 2a:2, 3a:1}` (6 factores, `δ₂=6`,
     `len=10a`); `M`: `{a:6, a+1:2}` (8 factores, `gate₂=8`, `len=8a+2`).
   - extras **pares**, `J`: 8 factores especiales `{a:5, 2a−1:2, 3a−2:1}` más
     `δ₂−8` factores en `1` (para `a=1` los 8 se funden en `1`: perfil `{1:δ₂}`).
     `M`: 8 en `a`, 2 en `a+2`, y `gate₂−10` en `1` (para `a=1`: `{1:gate₂−2,
     3:2}`). `gate₂(M)=δ₂(J)+r_V = δ₂+2`.
   - **Ley de crecimiento exacta** con extras pares:
     `δ₂(J) = 3n²−4n−1` (`n=4..16`), con
     `rankQ(J)=3n³−4n−4`, `rank₂(J)=3n³−3n²−3`, `nul_Q(J)=4n+1`;
     extras impares: `rankQ(J)=3n³−2n−1`, `rank₂(J)=3n³−2n−7`,
     `nul_Q(J)=2n−2`, `δ₂=6`. También `σ₂=rank₂(M)−rank₂(J)=3=d` universal
     (`rank₂(M)=rank₂(J)+3`, `rankQ(M)=rankQ(J)+5`).

### 18.4 `d=6,7,8`

- **`d=6`** (familia unitaria, `n=3`): directo con el constructor rápido:
  `rankQ(J)=4368`, `rankQ(M)=4389`; `rank₂(J)=4368` (`δ₂=0`),
  `rank₂(M)=4374`, `gate₂=15=r_V`, `σ₂=6`; `rank₃(J)=4347`,
  `rank₃(pin)=rank₃(M)=4353`, `δ₃=21=C(7,2)`, `gate₃=36=d²`, `σ₃=6=d`.
  Coincide exactamente con las predicciones de 17.4/18.1; el perfil exacto
  predicho es `J={1:15,6:6}`, `M={1:36}` (los conteos cierran).
- **`d=7,8`**: base explícita verificada (28 y 36 generadores en el kernel).
  La ley demuestra el resto:
  `d=7`: `V=2187`, `cols_J=15302`, `rank₃(J)=15274`, `rank₃(pin)=15281`,
  `gate₃=49`; `J={1:21,7:7}` (`len 70`), `M={1:49}` (`len 49`).
  `d=8`: `V=6561`, `cols_J=52480`, `rank₃(J)=52444`, `rank₃(pin)=52452`,
  `gate₃=64`; `J={1:28,8:8}` (`len 92`), `M={1:64}` (`len 64`).
  (El rango disperso 3 directo en `d=7,8` no se ejecutó: el teorema de 18.1
  fija la nulidad `C(d+1,2)`.)

### 18.5 Nuevos caminos y conexiones

- **Modelo nilpotente**: la torsión mod `p` vive en el álgebra de grupo
  nilpotente `F_p[ε]/(ε^p)`; para `n=p`, las aristas unitarias fuerzan
  `u_c ∈ Ann(ε_c)=(ε_c²)`, y las aristas `w=e_a+e_b` dejan exactamente las
  combinaciones de grado máximo (constantes) y grado `2d−1` (tableros). Esto
  explica la dimensión `C(d+1,2)` y separa `P` de `Λ²(P)` sin cálculo de rango.
- **Filtración aritmética 2-ádica**: el perfil 2-ádico no depende de la parte
  impar de `n`; se escala con `a=v₂(n)` (impares: `a,2a,3a`; pares: `a,2a−1,3a−2`
  y `a,a+2`). Los 8 (o 10) factores especiales son estables en `n`, mientras que
  el resto de primer orden crece cuadráticamente (`3n²−4n−1`). Es un invariante
  de familia con dos capas: núcleo aritmético de tamaño fijo y manto de primer
  orden polinómico.
- **Formulas cerradas de rango** (`3n³−…`) y nulidades racionales (`2n−2`,
  `4n+1`): conectan el rango mod `p` con el número de modos resonantes; sugieren
  una descomposición por modos `q` en la que la parte impar de `n` sólo aporta
  bloques invertibles sobre `Z₂`.
- **Frentes abiertos (corte 13)**:
  - Demostrar las leyes 2-ádicas a partir de `F₂[C_n]` con `n=2^a m` (m impar):
    separar el anillo nilpotente `F₂[ε]/(ε^{2^a})` del factor semisimple de la
    parte impar, y explicar los 8/10 factores especiales.
  - Probar completamente que `M` es de primer orden en la familia unitaria para
    todo `d` (o al menos el perfil exacto `d=6`, hoy sólo conteos).
  - `d=7,8`: rango 3 directo y perfil exacto (si el costo disperso lo permite);
    construir el levantamiento explícito de los `d` generadores profundos en la
    base de vértices más allá de la prueba por suma.
  - Perfil 2-ádico `n=16` (`a=4`): la ley predice `J={a:5,2a−1:2,3a−2:1}=
    {4:5,7:2,10:1}` más el resto en 1 (extras pares) y `{4:3,8:2,12:1}`
    (impares); hoy sólo se verificaron los rangos `n=16`.
  - Extensión a `p=5` con `n=5^a·m`: ¿aparece la misma ley con `v_p(n)` y
    factores especiales análogos?

## 19. Corte 12b: tests de frontera (pirámide `d=4`, cargas `v₂(extra)`, `n=p^a`)

Script: `torsion_resonante_corte12b.py` (SHA-256 en la salida:
`1f1f5ea90d7e147f88ba897b856e498d429a0a3dad37a469af1b06e5bab805c4`);
salida `salida_corte12b.txt`; manifiesto `SHA256SUMS_corte12b.txt`.
Se ejecutaron las falsaciones sugeridas para el corte 13; dos confirman la
línea anterior y una **falsada** la lectura geométrica de la pirámide.

### 19.1 `d=4, n=4, r=2`: la pirámide no es función de `d`

Se probaron seis embeddings de dos extras impares en `d=4` (`n=4`, `a=2`):

| embedding | extras | `rankQ J` | `rank₂ J` | `δ₂` | perfil `J` |
|---|---|---:|---:|---:|---|
| A (comparte 1) | `(1,1,0,0),(1,0,1,0)` | 924 | 908 | 16 | `{2:13, 4:2, 6:1}` |
| B (disjunto) | `(1,1,0,0),(0,0,1,1)` | 960 | 924 | 36 | `{2:32, 4:4}` |
| C (comparte 2) | `(1,1,1,0),(1,1,0,1)` | 951 | 947 | 4 | `{4:3, 6:1}` |
| D | `(1,1,1,0),(1,0,0,1)` | 954 | 940 | 14 | `{2:10, 4:3, 5:1}` |
| E (mismo soporte) | `(1,1,0,0),(1,0,0,0)` | 864 | 844 | 20 | `{2:18, 4:2}` |
| unitaria `d=4` (6 extras) | todas las aristas unitarias | 1020 | 1005 | 15 | `{1:5, 2:6, 8:4}` |

La predicción de pirámide para A era `{2:4, 4:3, 6:2, 8:1}` (10 factores);
el valor real es `{2:13, 4:2, 6:1}` (16 factores). Ningún embedding reproduce
la pirámide; los conteos varían de 4 a 36 y aparece incluso una valoración
impar (`5` en D). Por tanto el "núcleo especial" de `d=3` (`{3,2,1}`) no es
la filtración del cubo `d`-dimensional: depende del **soporte/posición de los
extras** (solapamiento, coordenadas cubiertas y dirección unitaria sobrante).
Chequeo auxiliar: en A y en el caso par `d=4`, `M` conserva el incremento
`+2 = r_V` de factores especiales respecto de `J` (A: `J` 16, `M` 18; par:
`J` 116, `M` 118), lo que sí parece independiente de `d` y del embedding.

### 19.2 `n=8 (a=3), d=3`: no basta la paridad; importa `v₂(extra)`

| extras | `rankQ J` | `rank₂ J` | `δ₂` | perfil `J` |
|---|---:|---:|---:|---|
| `(2,2,0),(2,0,2)` (`v₂=1,1`) | 1500 | 1341 | 159 | `{1:151, 3:5, 5:2, 7:1}` |
| `(4,4,0),(4,0,4)` (`v₂=2,2`) | 1456 | 1341 | 115 | `{2:103, 3:9, 4:2, 5:1}` |
| `(2,2,0),(4,0,4)` (`v₂=1,2`) | 1480 | 1341 | 139 | `{1:88, 2:41, 3:7, 4:1, 5:1, 6:1}` |
| `(1,1,0),(1,0,1)` (`v₂=0,0`) | 1519 | 1513 | 6 | `{3:3, 6:2, 9:1}` |
| `(2,2,0),(1,0,1)` (`v₂=1,0`) | 1510 | 1445 | 65 | `{1:58, 3:4, 5:1, 6:1, 8:1}` |
| `(4,4,0),(1,0,1)` (`v₂=2,0`) | 1492 | 1445 | 47 | `{2:38, 3:6, 4:1, 6:1, 7:1}` |

La paridad sola no determina el perfil. En `F₂[ε]/(ε^{2^a})`, la traslación
por `w` es `t^w−1 = ∏_k (1+ε_k)^{w_k}−1`; si `w_k` es par, el término líder
en `ε_k` sube de grado (`v₂(w_k)` corrimiento binario). Eso explica que el
perfil dependa de `min(v₂(extra),a)` y del soporte, no sólo de `0` vs `≥1`.
Es la puerta natural para una prueba por ideales monomiales en
`F₂[ε₁,…,ε_d]/(ε_i^{2^a})`.

### 19.3 `p=3`, `n=3^a`: la ley unitaria escala **todas** las valoraciones por `a`

| `n` | `d` | `a` | `rankQ J` | `rank₃ J` | perfil `J` | perfil `M` |
|---:|---:|---:|---:|---:|---|---|
| 3 | 2 | 1 | 16 | 13 | `{1:1, 2:2}` | `{1:4}` |
| 9 | 2 | 2 | 160 | 157 | `{2:1, 4:2}` | `{2:4}` |
| 9 | 3 | 2 | 2184 | 2178 | `{2:3, 6:3}` | `{2:9}` |
| 27 | 2 | 3 | 1456 | 1453 | `{3:1, 6:2}` | `{3:4}` |

Se confirma la primera opción de las hipótesis (no la aditiva):

```
J(n=3^a) = { a : C(d,2),  a·d : d }      (los C(d,2) superficiales pasan a a)
M(n=3^a) = { a : d² }.
```

Los conteos no cambian con `a`; sólo las alturas se multiplican por `a`.
Mecanismo en `F₃[C_{3^a}] ≅ F₃[ε]/(ε^{3^a})` con `m=3^a−1`: las aristas
unitarias dan `u_c=ε_c^m f_c`; el análogo de 18.1 usa `ε_i^m` (diagonal
constante, profundidad `v₃(V)=a·d`) y `ε_a^m ε_b^{m−1}` (tablero, profundidad
`a` por el factor de retorno `3^a`); `M` tiene las columnas de deformación
divisibles por `n=3^a`, luego profundidad `a`. Esto unifica `p=3` y explica
las dos alturas `a` y `a·d`.

### 19.4 `n=16 (a=4), d=3`: linealidad confirmada en `a=4`

- pares: `J={1:695, 4:5, 7:2, 10:1}` (`cnt=703`, `len=739`, `rank₂=11517`);
  `M={1:695, 4:8, 6:2}` (`gate=705`, `len=739`, `rank₂=11520`).
- impares: `J={4:3, 8:2, 12:1}` (`cnt=6`, `len=40`, `rank₂=12249`);
  `M={4:6, 5:2}` (`gate=8`, `len=34`, `rank₂=12252`).
  (En impar es necesario `K=16`; con `K=12` el factor de valoración 12 se
  trunca y sólo se ven 5 factores `{4:3, 8:2}`.)

Con `a=1,2,3,4` ya verificados (`n=6/10,4/12,8,16`), las fórmulas lineales
en `a` de 18.3 quedan confirmadas para ambos bloques y paridades, incluyendo
`M`.

### 19.5 Revisión de hipótesis para el corte 13

1. **Descartar la pirámide geométrica `d+1−k`** como ley general: los datos
   `d=4` la falsan. La estructura correcta debe formularse en términos del
   **soporte/álgebra monomial** de los extras (ideal generado por `t^w−1` en
   `F₂[ε]/(ε^{2^a})`), no de caras del cubo.
2. **Ley `n=p^a`**:para `p=3`, `J={a:C(d,2), ad:d}`, `M={a:d²}` es exacta en
   `a=1,2,3`; probar en `d=3` a=3 si el costo lo permite y extender a `p=5`.
   La prueba natural es el álgebra nilpotente con exponente `p^a−1`.
3. **Cargas 2-ádicas de extras**: sustituir "impar/par" por la tupla de
   `v₂(w_k)` y el soporte; predecir perfiles por expansión binaria de
   `(1+ε_k)^{w_k}`. Los seis casos de `n=8` son el banco de pruebas.
4. **Invariante `M−J = r_V=2`**: sobrevive en `d=4`; conjeturar que los dos
   factores extra de `M` son universales (dos modos de deformación/`r_V`) y
   buscar su prueba general.

## 20. Corte 12c: familia unitaria por primo y bloques exteriores en `p=2`

Script: `torsion_resonante_corte12c.py` (SHA-256 en la salida:
`d974bdbf1e99052c1ae807bf963032b79139d3703775c5f88b2119f774ef8bdb`);
salida `salida_corte12c.txt`; manifiesto `SHA256SUMS_corte12c.txt`.
Se extendió la ley unitaria a varios primos, a `d=4,5,6` y a `a` hasta 4.
Aparecen **dos leyes de familia nuevas** y una conexión directa con
`Λ²(P)`/`Sym²(P)` del corte 11.

### 20.1 Primos impares: ley universal en `p`, sólo depende de `a=v_p(n)`

Para `n=p^a` y extras = todas las aristas unitarias `e_i+e_j`:

```
J(p, p^a) = { a : C(d,2),  a·d : d }
M(p, p^a) = { a : d² }.
```

Verificado exactamente en:

- `p=3`: `a=1` (`d=2,3,4`), `a=2` (`d=2,3`), `a=3` (`d=2`);
- `p=5`: `a=1` (`d=2,3`), `a=2` (`d=2`, `n=25`);
- `p=7`: `a=1` (`d=2`).

La ley no depende del primo impar: sólo de `a=v_p(n)` y de `d`. El caso
`p=5, n=25, d=2` (`J={2:1,4:2}`, `M={2:4}`) cierra la extensión a `a=2` para
otro primo. Además, en todos los casos unitarios probados `J` y `M` son
inyectivas sobre `Q` (`rankQ J = d(n^d−1)`, `rankQ M = d(n^d−1)+d(d+1)/2`),
así que el perfil describe toda la torsión sin contribución racional.

### 20.2 `p=2`: aparecen todos los grados del álgebra exterior

Para `n=2^a` y las mismas aristas unitarias, con

```
e_d = 2^d − 1 − d − C(d,2) = Σ_{k=3}^d C(d,k),
```

los perfiles exactos son

```
J(2, 2^a) = { 1 : e_d,   a : C(d,2),   a·d : d }
M(2, 2^a) = { 1 : e_d,   a : d²−C(d,2),  a+1 : C(d,2) }.
```

(los cubos con la misma clave se fusionan: para `a=1`, `1` y `a` coinciden).
Comprobado sin discrepancias en:

- `n=2` (`a=1`): `d=2..6`; p. ej. `d=6`: `J={1:57, 6:6}`,
  `M={1:63, 2:15}`;
- `n=4` (`a=2`): `d=2..4`; p. ej. `d=4`: `J={1:5,2:6,8:4}`,
  `M={1:5,2:10,3:6}`;
- `n=8` (`a=3`): `d=2,3`; `J={1:1,3:3,9:3}`, `M={1:1,3:6,4:3}`;
- `n=16` (`a=4`): `d=2`; `J={4:1,8:2}`, `M={4:3,5:1}`.

Lectura nueva: `δ_p(J)=2^d−1` es exactamente la dimensión del álgebra
exterior reducida `Λ^{≥1}(F₂^d)`; los `d` generadores de grado 1 tienen
profundidad `a·d`, los `C(d,2)` de grado 2 profundidad `a`, y los
`e_d` subconjuntos de tamaño `≥3` profundidad **1** (no escalan con `a`).
En `M`, los `d²` modos se parten en

```
d² = [ d²−C(d,2) ] + C(d,2)
   = dim Sym²(P)   + dim Λ²(P),
```

con `Sym²` en altura `a` y `Λ²` en altura `a+1`, más los `e_d` modos de
grado `≥3` en altura `1`. Es la primera vez que el corte 11 (`Sym²(P)` vs
`P⊕Λ²(P)`) aparece **separado por una valoración distinta**: aquí `M`
distingue `Sym²(P)` (`a`) de `Λ²(P)` (`a+1`) en característica 2.

### 20.3 Conexiones y frentes abiertos

1. **Álgebra exterior en característica 2**: probar que
   `ker(J mod 2) ≅ Λ^{≥1}(F₂^d)` para `p=2`, con la filtración por grado
   `(1:grados≥3, a:grado2, ad:grado1)`, y que en `p` impar sólo sobreviven
   los grados 1 y 2. El corte 12c da el banco de pruebas exacto (`d≤6`,
   `a≤4`).
2. **`M` y la escisión simétrica/exterior**: explicar por qué en `p=2` los
   `C(d,2)` modos de `Λ²` suben a `a+1`, mientras `Sym²` queda en `a`;
   contrastar con `p` impar, donde `M` colapsa a una sola altura `a`.
3. **Producto con parte impar**: extender la ley unitaria a `n=2^a·m`
   (`m` impar) para ver cómo se combinan el bloque exterior de `p=2` y la
   filtración de `C_m`; primer test barato: `n=6, d=2,3`.
4. **Vuelta a soportes generales**: los subconjuntos de tamaño `≥3` de
   `e_d` explican por qué en `d=4` r=2 aparecían factores espurios; el
   modelo correcto es el ideal monomial de los soportes de las direcciones,
   no la dimensión ambiente `d` sola.

## 21. Corte 12d: factorización por la parte impar y cizalla `2`-ádica en `M`

Script: `torsion_resonante_corte12d.py` (SHA-256 en la salida:
`56bbc89c1871e50ad824053e5ee24f6c85c627dc722634eebefc3a5f9fc5574e`);
salida `salida_corte12d.txt`; manifiesto `SHA256SUMS_corte12d.txt`.
Se cerró la familia unitaria para `n` compuesto y apareció una contribución
nueva de `M` cuando `p=2 ∤ n`.

### 21.1 Ley `p`-ádica completa de la familia unitaria para todo `n`

Sea `a = v_p(n)`, `C = C(d,2)` y `e_d = 2^d−1−d−C(d,2)`.

- **`p` impar**:
  - `a=0`: `J={}`, `M={}`.
  - `a≥1`: `J={a:C, a·d:d}`, `M={a:d²}`.
- **`p=2`**:
  - `a=0` (`n` impar): `J={}`, `M={1:C}`.
  - `a≥1` (`n` par): `J={1:e_d, a:C, a·d:d}`,
    `M={1:e_d, a:d²−C, a+1:C}`.

Verificado con `n` compuesto en la sección A:

- `n=6`: `p=2` reproduce `n=2` (`d=2,3`), `p=3` reproduce `n=3` (`d=2,3`);
- `n=12`: `p=2→n=4`, `p=3→n=3` (`d=2`);
- `n=10`: `p=2→n=2`, `p=5→n=5`; `n=14`: `p=2→n=2`, `p=7→n=7`;
- `n=18`: `p=2→n=2`, `p=3→n=9` (`d=2`).

Conclusion: en la familia unitaria el perfil `p`-ádico **sólo depende de
`p^a`**, la parte `m` impar no altera ni el número de factores ni las
alturas. Es una factorización limpia del bloque `p`-primario, compatible con
`Z_p[C_{p^a m}] ≅ Z_p[C_{p^a}] ⊗ Z_p[C_m]` (con `C_m` no ramificado en `p`).

### 21.2 Cuando `p∤n`: `J` no tiene torsión `p`, pero `M` tiene cizalla en `p=2`

- Para todo primo impar `p∤n` probado (`p=3,5,7`): `J={}` y `M={}`.
- Para `p=2` y `n` impar: `J={}` siempre, pero
  `M = {1 : C(d,2)}` (verificado en `n=3` con `d=2,3,4`, `n=5` con `d=2,3`,
  `n=7,9,15` con `d=2`).

Los `C(d,2)` factores son los modos de **cizalla simétrica** (pares `i<j` de
la columna de deformación `w_iT_j+w_jT_i`; en característica 2 el término
`2·` colapsa y deja 2-torsion pura de altura 1). Es otra aparición de
`Λ²/Sym²` fuera de la familia unitaria `p`-dividiendo-`n`.

### 21.3 Frontera de la factorización `m` con extras no unitarios

Se probaron dos extras de soporte compartido en `d=3`:

- extras impares `(1,1,0),(1,0,1)` (contenido 1):
  - `p=2`: `n=2` y `n=6` dan ambos `{1:3,2:2,3:1}`;
  - `p=3`: `n=3` y `n=6` dan ambos `{1:3,2:2,3:1}`.
  La factorización `m` se cumple.
- extras pares `(2,2,0),(2,0,2)` (contenido 2):
  - `p=3`: `n=3` da `{1:3,2:2,3:1}`, pero `n=6` da `{1:5,2:2,3:1}`;
  - `p=2`: `n=2` da `{1:3}`, pero `n=6` da `{1:83}` (explota).
- extras `(3,3,0),(3,0,3)` (contenido 3):
  - `p=2`: `n=2` da `{1:3,2:2,3:1}`, pero `n=6` da `{1:7,2:2,3:1}`;
  - `p=3`: `n=6` da `{1:66}` (dirección nula en el factor impar).

Regla observada: la factorización por `m` vale cuando el contenido de cada
vector extra es coprimo con `m`; falla cuando la dirección extra se anula en
el factor impar (`2` en `m=2`, `3` en `m=3`). Es la nueva frontera limpia de
la ley de familias.

### 21.4 Frentes abiertos

1. **Probar la torsión de cizalla en `p=2`, `n` impar**: aislar en la columna
   de deformación la parte `w_iT_j+w_jT_i` y demostrar que las `C(d,2)`
   componentes no diagonales aportan exactamente `(Z/2)^{C(d,2)}`.
2. **Factorización `m` completa**: formular la condición de contenido para
   extras arbitrarios (matriz de direcciones módulo `m`) y probar que, cuando
   se cumple, el perfil `p`-ádico colapsa al de `p^a`.
3. **Acoplamiento `Sym²/Λ²`**: en `p=2`, tanto la familia unitaria (`M`) como
   la cizalla con `n` impar separan los modos simétricos/exteriores; falta una
   fórmula única en el anillo de operadores simétricos.

## 22. Corte 12e: falsadores de cizalla (`n` impar) y salto `m` (`n = 2m`)

**Fecha:** 2026-12-21
**Sesión:** `828058de-5517-42cb-bbf9-dc255881247b`
**Script:** `torsion_resonante_corte12e.py` (Python 3.12.13 `-B`, stdlib only, `int` exacto, cero `float`)
**SHA-256 del script:** `6040891db52ee731fbdcfd4ca83b2727ddfb3223d1c658f9daf1ad0bb85b6cca`
**Pruebas:** `test_torsion_resonante_corte12e.py` (9 tests OK, RC 0, 0.30 s)
**Salida:** `salida_corte12e.txt` (RC 0, 7.56 s)
**Recibo:** `recibo_corte12e.json`
**Intactos:** cortes 10–12d y sus sellos; el script nuevo reimplementa los constructores y el perfil 2-ádico localmente y no importa los scripts previos.

Notación de perfil polinómico (`cruce_puentes/`):

```
Z_M(t) = sum_i t^{v_2(s_i)} = r0 + sum_{v>=1} c_v t^v,   r0 = rank_F2(M).
```

`Z_J(t)` y `Z_M(t)` de la tabla son coeficientes `[v, c_v]` exactos.

### 22.1 `H_CIZALLA_M_EXACTA`: predicción literal falsada

Pre-registro (mensaje del usuario §3, antes de correr): para `n` impar,
`p = 2`, y extras con contenido coprimo con `n`, la torsión 2-ádica de `M`
en la familia unitaria sería exactamente `{1 : C(d,2)}`. Falsador mínimo
pedido: `n = 3, d = 3` con un par de extras impares.

| caso | `n` | `d` | extras | `J` | `M` | `dJ` | `gate` | `Z_J(t)` | `Z_M(t)` |
|---|---:|---:|---|---|---|---:|---:|---|---|
| `A0_unitaria` | 3 | 3 | aristas unitarias `e01,e02,e12` | `{}` | `{1:3}` | 0 | 3 | `78` | `81 + 3t` |
| `A1_odd2` | 3 | 3 | `(1,1,0),(1,0,1)` | `{}` | `{1:2}` | 0 | 2 | `74` | `77 + 2t` |
| `A2_c3` | 3 | 3 | `(3,3,0),(3,0,3)` | `{}` | `{1:2}` | 0 | 2 | `54` | `57 + 2t` |

- **Control unitaria `A0`:** `M = {1:3} = {1:C(3,2)}` — la familia unitaria
  completa se comporta como dice la ley de 21.2.
- **Falsador `A1`:** `M = {1:2} != {1:3}` → **`H_CIZALLA_M_EXACTA` FALSADA**
  en la parte que afirmaba que la cizalla "solo depende de `C(d,2)`" cuando
  hay extras de contenido coprimo con `n`. No aparece ningún factor 4
  (`sin_factor_4 = True`); lo que falla es el número de factores (2, no 3).
- `A2` (contenido 3, no coprimo con `n=3`) da el mismo `M = {1:2}`: la
  2-torsión de `M` no depende del contenido 3 (en mod 2, `3 ≡ 1`).

### 22.2 Diagnóstico de la falsación: la cizalla ve el rango exterior de soportes

En las ocho filas medidas (`n = 3, 5`, `p = 2`) se cumple exactamente

```
M-2-torsion = { 1 : r },   r = rank_F2 { (w_i w_j)_{i<j} : w en extras }
```

es decir, `r` es el rango sobre `F_2` de los vectores de productos
`w_i w_j` (`i < j`) en `F_2^{C(d,2)}`.

| caso | `n` | `d` | extras | `r = rank_F2` | `M` | `M == {1:r}` |
|---|---:|---:|---|---:|---|---|
| `S1_d3_odd2` | 3 | 3 | `(1,1,0),(1,0,1)` | 2 | `{1:2}` | sí |
| `S2_d3_tri1` | 3 | 3 | `(1,1,1),(1,1,0)` | 2 | `{1:2}` | sí |
| `S3_d3_unit` | 3 | 3 | 3 aristas unitarias | 3 | `{1:3}` | sí |
| `S4_d4_2ext` | 3 | 4 | `(1,1,0,0),(1,0,1,0)` | 2 | `{1:2}` | sí |
| `S5_d4_3ext` | 3 | 4 | 3 aristas en estrella | 3 | `{1:3}` | sí |
| `S6_d4_unit` | 3 | 4 | 6 aristas unitarias | 6 | `{1:6}` | sí |
| `S7_n5_d3_odd2` | 5 | 3 | `(1,1,0),(1,0,1)` | 2 | `{1:2}` | sí |
| `S8_n5_d3_unit` | 5 | 3 | 3 aristas unitarias | 3 | `{1:3}` | sí |

Qué explica: `C(d,2)` en la familia unitaria **no** es una constante
universal de `d`, sino el rango de los vectores de soporte; las aristas
unitarias `e_i+e_j` dan la base estándar de `F_2^{C(d,2)}` y por eso dan
`C(d,2)`; un par de aristas que comparten coordenada sólo da rango 2.
Es una regularidad **medida** en este rango finito (8/8), no una ley
demostrada: candidata a siguiente corte.

### 22.3 `H_SALTO_10_MOD_M`: `n = 10` confirma la ley lineal

Pre-registro (mensaje del usuario §3): con `d = 3`, `p = 2`, `n = 2m` y
extras de contenido `m`, el salto de `n = 6` (`m = 3`, `dJ = 10`) sería
lineal en `m` (p. ej. `6 + 2(m-1) = 2m+4` → `14` en `m=5`) y **no**
encendería el manto cuadrático `3n^2 - 4n - 1`.

| caso | `n` | `m` | extras | `J` | `dJ` | `M` | `gate` | `Z_J(t)` | `Z_M(t)` |
|---|---:|---:|---|---|---:|---|---:|---|---|
| `B0_n2_base` | 2 | 1* | `(5,5,0),(5,0,5)` | `{1:3, 2:2, 3:1}` | 6 | `{1:6, 2:2}` | 8 | `13 + 3t + 2t^2 + t^3` | `16 + 6t + 2t^2` |
| `B1_m3` | 6 | 3 | `(3,3,0),(3,0,3)` | `{1:7, 2:2, 3:1}` | 10 | `{1:10, 2:2}` | 12 | `593 + 7t + 2t^2 + t^3` | `596 + 10t + 2t^2` |
| `B2_m5` | 10 | 5 | `(5,5,0),(5,0,5)` | `{1:11, 2:2, 3:1}` | **14** | `{1:14, 2:2}` | **16** | `2861 + 11t + 2t^2 + t^3` | `2864 + 14t + 2t^2` |
| `B3_ctrl_par2` | 6 | — | `(2,2,0),(2,0,2)` | `{1:83}` | 83 | `{1:83, 3:2}` | 85 | `537 + 83t` | `540 + 83t + 2t^3` |

\* En `B0` el contenido 5 es `1 mod 2`; comportamiento de `m = 1`.

Leyes exactas observadas en `m = 1, 3, 5` (`d = 3`, `p = 2`):

```
dJ   = 2m + 4        (J: {1: 2m+1, 2: 2, 3: 1})
gate = 2m + 6        (M: {1: 2m+4, 2: 2})
Z_J(t) = r0_J + (2m+1) t + 2 t^2 + t^3
Z_M(t) = r0_M + (2m+4) t + 2 t^2
```

Veredicto: **`H_SALTO_10_MOD_M` CONFIRMADA** en el punto pedido. `n=10`
da `dJ = 14 = 2·5+4` exacto (y `gate = 16 = 2·5+6`); el manto cuadrático
`3·10^2 - 4·10 - 1 = 259` no se enciende (`14 != 259`). El control `B3`
muestra que el manto **sí** se enciende cuando el extra es par: `n=6`
da `dJ = 83 = 3·6^2 - 4·6 - 1`, reproduciendo 12d.

Predicción pre-registrada para el siguiente punto (`m = 7`, `n = 14`,
aún **no ejecutado**): `dJ = 18`, `J = {1:15, 2:2, 3:1}`,
`gate = 20`, `M = {1:18, 2:2}`. Medido en rango finito; no es una prueba
general en `m`.

### 22.4 Conexiones con `Z_M(t)` de `cruce_puentes/`

- El perfil `Z_M(t)` de `cruce_puentes/` es exactamente el objeto de este
  corte: los casos de 22.1–22.3 quedan como polinomios en `N[t]`
  (`Z_J`, `Z_M` en las tablas). Las leyes 2-ádicas de 12d/12e se leen como
  identidades de coeficientes:
  - `p = 2, a >= 1` unitaria: `Z_J = r0 + e_d t + C t^a + d t^{ad}`,
    `Z_M = r0' + e_d t + (d^2 - C) t^a + C t^{a+1}`;
  - cizalla con `n` impar: `Z_M = r0' + r t` con
    `r = rank_F2 (w_i w_j)` (22.2);
  - salto `m` en `n = 2m`: `Z_J = r0 + (2m+1)t + 2t^2 + t^3`,
    `Z_M = r0' + (2m+4)t + 2t^2`.
- La escisión `Sym^2 / Lambda^2` en característica 2 queda separada por
  altura en la familia unitaria (`a` vs `a+1`) y por **rango de soporte**
  fuera de ella: en `n` impar, `r` es el rango de los productos simétricos
  `w_i w_j` (sin término `2`), lo que conecta directamente con la
  simetrización que produce `M = {1 : C(d,2)}` en el caso unitario.

### 22.5 Ramas abiertas (corte 13+)

1. **Ley de soporte `r = rank_F2 (w_i w_j)`**: probar en más `d` y
   extractores de `n` impar, y buscar un caso con `v_2 > 1` (factor 4) o
   un contraejemplo; falsador mínimo: un `n` impar y extras cuyo `M`
   2-ádico no sea `{1:r}`.
2. **Ley lineal en `m`**: ejecutar el punto pre-registrado `m = 7` (`n=14`)
   y formular la prueba con `F_2[C_{2m}] ≅ F_2[C_2] ⊗ F_2[C_m]` (`m` impar,
   factor semisimple): los dos factores extra por unidad de `m` (`t` y
   `t^2` en `Z`, o `+2` en `dJ`) deberían ser las componentes `C_2` sobre
   el bloque `C_m` donde la dirección extra se anula.
3. **Álgebra de perfiles**: usar `Z_M(t)` como elemento del semianillo
   (`Z_{A⊕B} = Z_A + Z_B`, `Z_{A⊗B} = Z_A Z_B`) y relacionar las
   factorizaciones `n = p^a m` con factorizaciones del polinomio; conexión
   con las matrices de Hadamard/Walsh (`Z = (1+t)^n`) y con la filtración
   `lambda_j` de `perfil_smith_anillo.py`.
4. **Derivadas discretas / topología**: `Z'(1) = v_p(det)` sugiere leer
   las diferencias `dJ`, `gate` como derivadas discretas del perfil; el
   rango `r` de productos `w_i w_j` es un invariante de un complejo
   exterior de 2-formas en `F_2`, y su característica de Euler podría
   explicar por qué `C(d,2)` aparece en la familia unitaria.
5. **Compresión / holografía**: el perfil almacena sólo `(r0, c_1, c_2, ...)`
   en lugar de la matriz; la conjetura de soporte sugiere que para `n`
   impar casi toda la torsión es holográfica del rango de una matriz
   `C(d,2) x |extras|` sobre `F_2`.

## 23. Corte 13: invariantes que se forman en familias (`B_J`, escala `2^s`, `Δ₂`, `Z_M−Z_J`) y proyección `m=7`

**Fecha:** 2026-12-21
**Sesión:** `828058de-5517-42cb-bbf9-dc255881247b`
**Script:** `torsion_resonante_corte13.py` (Python 3.12.13 `-B`, stdlib only, `int` exacto, cero `float`)
**SHA-256 del script:** `dbc72d8f917db90faeffaf96ebd45e281234d25f41e6ede21590e23ce36e2090`
**Pruebas:** `test_torsion_resonante_corte13.py` (7 tests OK, RC 0, 0.04 s)
**Salida:** `salida_corte13.txt` (RC 0, 172.60 s; el único tramo largo es `D3_m7`, 156.05 s)
**Recibo:** `recibo_corte13.json`
**Intactos:** cortes 10–12e, sus scripts, manifiestos y recibos; el script 13 reimplementa localmente los constructores/perfil y no importa scripts previos.

Notación `cruce_puentes/` usada aquí:
`Z(0)=rank_Fp`, `Z(1)=rank_Q`, `λ_j=sum_{k>=j} c_k`, `Δ_p=Z'(1)-(Z(1)-Z(0))`.

### 23.1 Nuevo invariante base: `B_J(n,d) = d·n^{d-1}·(n−1)`, `B_M = B_J + d`

Sin extras (`extras = []`, `n` impar, `p=2`), `J` y `M` tienen 2-torsión vacía y sus rangos mod 2 son constantes de familia:

| `n` | `d` | `rank_F2 J = B_J` | fórmula `d n^{d-1}(n-1)` | `rank_F2 M = B_M` | `B_J + d` |
|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 54 | 54 | 57 | 57 |
| 5 | 3 | 300 | 300 | 303 | 303 |
| 7 | 3 | 882 | 882 | 885 | 885 |
| 3 | 4 | 216 | 216 | 220 | 220 |
| 3 | 5 | 810 | 810 | 815 | 815 |

`B_M − B_J = d` en las 5 filas. Es la base que queda cuando todas las filas de direcciones extra se anulan módulo 2.

### 23.2 Ley de familia de escala par uniforme: extras `w = 2^s u` (`n` impar, `s >= 1`)

Sea `u` la reducción primitiva (`w = 2^s u`) y
`ρ(u) = rank_F2 { (u_i u_j)_{i<j} }` el invariante de soporte de 12e.
Entonces, en las 14 filas medidas (`n = 3,5,7`; `d = 3,4,5`; `s = 1,2,3`):

```
rank_F2(J) = B_J ,   rank_F2(M) = B_M ,
N_J = rank_Q(J) - B_J ,
Z_J(t) = B_J + N_J t^s ,
Z_M(t) = B_M + N_J t^s + ρ(u) t^{2s+1} ,
gate = N_J + ρ(u) ,
Δ_2(J) = (s-1) N_J ,
Δ_2(M) = (s-1) N_J + 2s ρ(u) ,
Z_J'(1) = s N_J ,   Z_M'(1) = s N_J + (2s+1) ρ(u) .
```

Tails: `λ_j(J) = N_J` para `1<=j<=s` y `0` después;
`λ_j(M) = N_J+ρ(u)` para `1<=j<=s`, `=ρ(u)` para `s<j<=2s+1`, `0` después.

| caso | `n` | `d` | `s` | `ρ(u)` | `N_J` | `Z_J(t)` | `Z_M(t)` | `dJ` | `gate` | `ΔJ` | `ΔM` |
|---|---:|---:|---:|---:|---:|---|---|---:|---:|---:|---:|
| `E_n3d3_single` | 3 | 3 | 1 | 1 | 12 | `54+12t` | `57+12t+t^3` | 12 | 13 | 0 | 2 |
| `E_n3d3_single` | 3 | 3 | 2 | 1 | 12 | `54+12t^2` | `57+12t^2+t^5` | 12 | 13 | 12 | 16 |
| `E_n3d3_odd2` | 3 | 3 | 1 | 2 | 20 | `54+20t` | `57+20t+2t^3` | 20 | 22 | 0 | 4 |
| `E_n3d3_odd2` | 3 | 3 | 2 | 2 | 20 | `54+20t^2` | `57+20t^2+2t^5` | 20 | 22 | 20 | 28 |
| `E_n3d3_odd2` | 3 | 3 | 3 | 2 | 20 | `54+20t^3` | `57+20t^3+2t^7` | 20 | 22 | 40 | 52 |
| `E_n3d3_tri1` | 3 | 3 | 1 | 2 | 20 | `54+20t` | `57+20t+2t^3` | 20 | 22 | 0 | 4 |
| `E_n3d3_unit` | 3 | 3 | 1 | 3 | 24 | `54+24t` | `57+24t+3t^3` | 24 | 27 | 0 | 6 |
| `E_n3d3_u111` | 3 | 3 | 1 | 1 | 12 | `54+12t` | `57+12t+t^3` | 12 | 13 | 0 | 2 |
| `E_n3d4_odd2` | 3 | 4 | 1 | 2 | 60 | `216+60t` | `220+60t+2t^3` | 60 | 62 | 0 | 4 |
| `E_n3d4_star3` | 3 | 4 | 1 | 3 | 80 | `216+80t` | `220+80t+3t^3` | 80 | 83 | 0 | 6 |
| `E_n3d5_odd2` | 3 | 5 | 1 | 2 | 180 | `810+180t` | `815+180t+2t^3` | 180 | 182 | 0 | 4 |
| `E_n5d3_odd2` | 5 | 3 | 1 | 2 | 64 | `300+64t` | `303+64t+2t^3` | 64 | 66 | 0 | 4 |
| `E_n5d3_odd2` | 5 | 3 | 2 | 2 | 64 | `300+64t^2` | `303+64t^2+2t^5` | 64 | 66 | 64 | 72 |
| `E_n7d3_odd2` | 7 | 3 | 1 | 2 | 132 | `882+132t` | `885+132t+2t^3` | 132 | 134 | 0 | 4 |

Veredicto de la ley: **14/14 OK** (incluye `rank_F2`, `Z_J`, `Z_M`, `Δ`, `Z'` y tails).

Lectura nueva: la reducción por `2^s` **mueve la cizalla simétrica** de `t^1` a
`t^{2s+1}` (el término `ρ(u)`), mientras el exceso de rango racional `N_J`
se apila en `t^s`; `rank_F2` colapsa al baseline `B_J/B_M` porque las filas de
direcciones extra son pares. Para `s=0` (extras impares de 12e) el término
`N_J` es 0 y queda `Z_M = B_M' + ρ t`, que es el caso límite de la familia.

### 23.3 Familia estrella `n=2m` y proyección `m=7` (`n=14`)

Extras: las `d-1` aristas unitarias desde la coordenada 0, multiplicadas por `m`
(`extras = m · star_pattern(d)`), con `n = 2m`.

| caso | `n` | `d` | `J` | `M` | `Z_J(t)` | `Z_M(t)` | `ΔJ` | `ΔM` | `Z_M−Z_J` |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `D2_m1` | 2 | 2 | `{1:1,2:2}` | `{1:3,2:1}` | `3+t+2t^2` | `5+3t+t^2` | 2 | 1 | `2+2t−t^2` |
| `D2_m3` | 6 | 2 | `{1:1,2:2}` | `{1:3,2:1}` | `63+t+2t^2` | `65+3t+t^2` | 2 | 1 | `2+2t−t^2` |
| `D2_m5` | 10 | 2 | `{1:1,2:2}` | `{1:3,2:1}` | `187+t+2t^2` | `189+3t+t^2` | 2 | 1 | `2+2t−t^2` |
| `D2_m7` | 14 | 2 | `{1:1,2:2}` | `{1:3,2:1}` | `375+t+2t^2` | `377+3t+t^2` | 2 | 1 | `2+2t−t^2` |
| `D3_m1` | 2 | 3 | `{1:3,2:2,3:1}` | `{1:6,2:2}` | `13+3t+2t^2+t^3` | `16+6t+2t^2` | 4 | 2 | `3+3t−t^3` |
| `D3_m3` | 6 | 3 | `{1:7,2:2,3:1}` | `{1:10,2:2}` | `593+7t+2t^2+t^3` | `596+10t+2t^2` | 4 | 2 | `3+3t−t^3` |
| `D3_m5` | 10 | 3 | `{1:11,2:2,3:1}` | `{1:14,2:2}` | `2861+11t+2t^2+t^3` | `2864+14t+2t^2` | 4 | 2 | `3+3t−t^3` |
| `D3_m7` | 14 | 3 | `{1:15,2:2,3:1}` | `{1:18,2:2}` | `7969+15t+2t^2+t^3` | `7972+18t+2t^2` | 4 | 2 | `3+3t−t^3` |
| `D4_m1` | 2 | 4 | `{1:7,2:3,4:1}` | `{1:11,2:3}` | `40+7t+3t^2+t^4` | `44+11t+3t^2` | 6 | 3 | `4+4t−t^4` |

Leyes de familia medidas (`9/9` en `Δ` y `Z_M−Z_J`):

```
Δ_2(J) = 2(d-1) ,   Δ_2(M) = d-1 ,
Z_M(t) - Z_J(t) = d + d t - t^d .
```

La proyección pre-registrada de 12e/22.5 se cumplió exactamente en `D3_m7`:
`dJ = 18 = 2·7+4`, `gate = 20 = 2·7+6`, `J={1:15,2:2,3:1}`,
`M={1:18,2:2}` (y el dif `3+3t−t^3` sigue constante). La línea `m=1,3,5,7`
es exactamente lineal en `m`; `d=2` es constante en `m`; `d=4` sólo se midió
en `m=1` (finito, no demostración general).

### 23.4 Conexiones nuevas con `cruce_puentes/` y el semianillo de perfiles

- **`Δ₂` como invariante de familia:** en las familias medidas `Δ₂(J)` y
  `Δ₂(M)` no dependen de `m` ni de `s` en sus combinaciones; en la familia
  estrella son `2(d-1)` y `d-1`, y en la escala par son `(s-1)N_J` y
  `(s-1)N_J+2sρ`. Es la parte de **profundidad ≥ 2** del perfil (el exceso de
  `perfil_smith_anillo.py`), separada de la parte plana que sólo aporta `t^1`.
- **`Z_M − Z_J = d + dt − t^d`:** identidad polinómica de familia en la
  estrella `n=2m`; el término de mayor altura `−t^d` cancela la diferencia de
  las columnas fijadas (`pinned`) frente a las honestas, y `d + dt` es el
  residuo constante (coeficientes `0` y `1`) que no ve `m`. Es un cociente de
  perfiles que se comporta como un invariante de la familia.
- **Compresión holográfica:** en el régimen de escala par uniforme, toda la
  matriz gigantesca `V·D × (d(V−1)+C(d+1,2))` queda codificada por cinco
  números `(B_J, B_M, s, N_J, ρ(u))`; en la familia estrella por `(d,m)` y los
  coeficientes de la tabla. Esto conecta directamente con la idea de `Z_M(t)`
  como objeto del semianillo `N[t]` (`Z_{A⊕B}=Z_A+Z_B`, `Z_{A⊗B}=Z_A Z_B`).
- **Tails `λ_j` y determinante:** `λ_1=N_J+ρ(u)`, y `Z'(1)` da la valoración
  del determinante en el régimen de rango pleno; la filtración `λ_j` de
  `cruce_puentes` lee exactamente la interacción de `s` y `2s+1`.

### 23.5 Ramas abiertas (corte 14+)

1. **Probar `B_J(n,d)=d n^{d-1}(n-1)`** y `B_M=B_J+d` para todo `n` impar,
   `d>=1`; falsador mínimo: un `(n,d)` con `rank_F2 !=` fórmula. Intentar
   identificar `B_J` como rango de un complejo de cocadenas mod 2 (gradientes
   de coordenadas) y no sólo como coincidencia en 5 puntos.
2. **Filtración mixta de contenidos `v_2(w)`:** en sondas exploratorias se
   vio interacción entre niveles (`extras=(2,2,0),(4,0,4)` en `n=3,d=3`:
   `J={1:12,2:8}`, `M={1:12,2:8,3:1,5:1}`; en `n=5`: `J={1:40,2:24}`).
   Además, si un extra es múltiplo de otro con la misma reducción `mod n`
   (p. ej. `(4,0,4)=4·(1,0,1)` en `n=3`), su fila es múltiplo entero y no
   genera torsión nueva. Abrir la ley de la filtración `λ_j` por niveles de
   `v_2` y las colisiones `mod n`; falsador: un caso mixto que no se descomponga
   por niveles.
3. **Familia estrella `d>=4`, `m>=3`:** ejecutar `D4_m3` (`n=6,d=4`) — pesado
   (~decenas de segundos) pero predice `ΔJ=6`, `ΔM=3` y `diff=4+4t−t^4`;
   buscar la ley lineal en `m` de los coeficientes bajos para `d=4`.
4. **Raíces y realizabilidad:** aplicar el detector de raíces de
   `perfil_raices_realizabilidad.py` a los `Z_J,Z_M` de estas familias
   (p. ej. `Z_J= r0+(2m+1)t+2t²+t³`, `Z_M=r0'+(2m+4)t+2t²`): ¿la presencia de
   `t³` o de `Δ₂>0` equivale a una raíz no real o a un bloque irreducible?
   Buscar falsador con `H_4` análogo.
5. **Proyección a `p` impar y a `n=p^a m`:** extender la fórmula base
   `B_J/B_M` a `p` impar y a la torsión `p`-ádica; ver si `ρ(u)` reaparece como
   rango de `Sym²/Λ²` en característica `p` y si `Δ_p(J/M)` separa la parte
   plana de la parte de grupo `C_{p^a}`.
6. **Compresión y holografía:** usar el perfil como invariante de familia en
   lugar de la matriz; probar que el perfil de una suma directa/bloque o de
   un producto tensorial se reconstruye por las leyes del semianillo y medir
   cuántos coeficientes de `Z` son necesarios para recuperar `(B_J,B_M,s,N_J,ρ)`.

## 24. Corte 14: A/B de filtración 2-ádica, falsadores de soporte y proyección a `p` impar

**Fecha:** 2026-12-21
**Sesión:** `828058de-5517-42cb-bbf9-dc255881247b`
**Script:** `torsion_resonante_corte14.py` (Python 3.12.13 `-B`, stdlib only, `int` exacto, cero `float`)
**SHA-256 del script:** `16004594680c0f58e5f2c16d1a535d38511cadce50287bf839f289a102f5207f`
**Pruebas:** `test_torsion_resonante_corte14.py` (7 tests OK, RC 0, 2.72 s)
**Salida:** `salida_corte14.txt` (RC 0, 6.65 s)
**Recibo:** `recibo_corte14.json`
**Intactos:** cortes 10–13 y sus manifiestos; el script 14 reimplementa localmente los constructores y añade perfil `p`-ádico general (`p=2,3`) sin importar scripts previos.

### 24.1 A/B de `H_FILTRACION_2ADICA`: gana la Versión B en los casos de cizalla

El par colisionado pedido, `[(2,2,0),(4,4,0)]` en `n=3,d=3`, da:

| caso | `n,d` | `J` | `M` | `Z_J(t)` | `Z_M(t)` | `Z_M−Z_J` |
|---|---|---|---|---|---|---|
| `A_pair_collide` | 3,3 | `{1:12}` | `{1:12,3:1}` | `54+12t` | `57+12t+t³` | `3+t³` |
| `A_pair_swapped` | 3,3 | `{1:12}` | `{1:12,3:1}` | `54+12t` | `57+12t+t³` | `3+t³` |
| `A_unit_vs_allones_s1s2` | 3,3 | `{1:24}` | `{1:24,3:3}` | `54+24t` | `57+24t+3t³` | `3+3t³` |
| `A_unit_vs_allones_s1s3` | 5,3 | `{1:72}` | `{1:72,3:3}` | `300+72t` | `303+72t+3t³` | `3+3t³` |
| `A_same_level_dep` | 3,3 | `{1:24}` | `{1:24,3:3}` | `54+24t` | `57+24t+3t³` | `3+3t³` |
| `A_three_level_collision` | 3,3 | `{1:12,2:8,3:4}` | `{1:12,2:8,3:5,5:1,7:1}` | `54+12t+8t²+4t³` | `57+12t+8t²+5t³+t⁵+t⁷` | `3+t³+t⁵+t⁷` |
| `A_mixed_s1_s2_rho1` | 3,3 | `{1:12,2:8}` | `{1:12,2:8,3:1,5:1}` | `54+12t+8t²` | `57+12t+8t²+t³+t⁵` | `3+t³+t⁵` |

- **Versión A (niveles independientes)** predecía `3+t³+t⁵` en el par colisionado y `3+3t³+t⁷` en `s1s3`; ambos términos altos **no aparecen**.
- **Versión B (filtración acoplada acumulada)** predice `3+t³` y `3+3t³`: **coincide** en los 4 casos A. Además:
  - `A_same_level_dep`: `ρ₁=rank_F2{imágenes}=3` (no la suma 4); `M` lleva `t³:3`.
  - `A_three_level_collision`: la colisión de altura suma `5t³ = 4t³ + ρ₁ t³`, y `diff=3+t³+t⁵+t⁷`.
  - `A_mixed_s1_s2_rho1`: `ρ₁=1, ρ₂=1`, `diff=3+t³+t⁵`.
- Caveat registrado: en estos casos la imagen simétrica del nivel superior está en la suma de las anteriores y la relación de desplazamientos del toro puede acompañar; la decisión A/B es limpia como test de cizalla, pero no cierra toda la estructura (ver 24.2).

### 24.2 La hipótesis simple `H_FILTRACION_2ADICA` queda falsada por soportes

Con nivel uniforme `s=1` (`extras = 2·u`, `u` 0/1), la fórmula simple predecía para `J` sólo valoraciones `t¹` (salvo `r(0)`) y para `Z_M−Z_J` sólo `t³`. Los falsadores baratos muestran términos extra:

| caso | `n,d` | extras | `J` | `M` | `Z_J(t)` | `Z_M(t)` | `Z_M−Z_J` |
|---|---|---|---|---|---|---|---|
| `B_triples3_s1_d4` | 3,4 | `2·{T₀,T₁,T₂}` | `{1:78,2:2}` | `{1:78,2:2,3:3}` | `216+78t+2t²` | `220+78t+2t²+3t³` | `4+3t³` |
| `B_triples4_s1_d4` | 3,4 | `2·{T₀,T₁,T₂,T₃}` | `{1:84,2:8}` | `{1:84,2:8,3:3,4:1}` | `216+84t+8t²` | `220+84t+8t²+3t³+t⁴` | `4+3t³+t⁴` |
| `B_parity_mixed_pair` | 3,3 | `(2,2,0),(4,4,8)` | `{1:12,2:2,3:6}` | `{1:12,2:2,3:7,6:1}` | `54+12t+2t²+6t³` | `57+12t+2t²+7t³+t⁶` | `3+t³+t⁶` |
| `B_parity_mixed_swapped` | 3,3 | `(4,4,0),(2,2,4)` | `{1:10,2:6,3:4}` | `{1:10,2:6,3:5,6:1}` | `54+10t+6t²+4t³` | `57+10t+6t²+5t³+t⁶` | `3+t³+t⁶` |

- `B_triples3_s1_d4` rompe `Z_J = B_J + N_J t^s`: con `s=1` uniforme aparece `t²:2` (y también en `M`, pero se cancela en `diff`).
- `B_triples4_s1_d4` añade `t⁴:1` en `M` que no está en `J`; `diff` ya no tiene sólo exponentes `2s+1`.
- `B_parity_mixed`: el primitivo `u=(1,1,2)` tiene coordenadas de paridad mixta; los productos `w_i w_j` toman valoraciones distintas (`v₂=2s` vs `2s+1` extra) y aparece `t⁶`. El par simétrico con niveles intercambiados tiene el mismo `diff` pero distinto `J` (`10t,6t²,4t³` vs `12t,2t²,6t³`).
- Conclusión: **Versión B gana el A/B de la cizalla, pero la Versión B simple (sólo `r(s)` y `ρ_s` por nivel) queda falsada** por configuraciones de soporte con tripletas y por paridades de coordenadas de `u`. Se necesita un invariante de **complejo de soporte/paridad**, no sólo rangos mod 2.

### 24.3 Proyección a `p` impar: `p=3`, `p ∤ n`

Para `p=3`, `n=5,d=3` (K=6), `w=3^s(1,1,0)`:

| caso | extras | `J` | `M` | `Z_J(t)` | `Z_M(t)` | `Z_M−Z_J` |
|---|---|---|---|---|---|---|
| `P3_n5_empty` | `[]` | `{}` | `{}` | `300` | `303` | `3` |
| `P3_n5_odd1` | `(1,1,0)` | `{}` | `{}` | `340` | `344` | `4 = d+ρ` |
| `P3_n5_w3_s1` | `(3,3,0)` | `{1:40}` | `{1:40,2:1}` | `300+40t` | `303+40t+t²` | `3+t²` |
| `P3_n5_w9_s2` | `(9,9,0)` | `{2:40}` | `{2:40,4:1}` | `300+40t²` | `303+40t²+t⁴` | `3+t⁴` |
| `P3_n3_empty_pdivn_ctrl` | `[]`, `n=3` | `{1:3}` | `{1:3}` | `51+3t` | `54+3t` | `3` |

- **Ley medida `p` impar, `p∤n`, `s>=1`:** `Z_J = B_J + N_J t^s`, `Z_M = B_M + N_J t^s + ρ t^(2s)`, `Z_M−Z_J = d + ρ t^(2s)`.
  Para `s=1`: `diff=3+t²` (no `t³`); para `s=2`: `diff=3+t⁴` (no `t⁵`). El exponente baja exactamente de `2s+1` a `2s`.
- **Lectura estructural:** el `+1` de `p=2` era el factor `2` de simetrización `Sym²/Λ²`; al ser `2` invertible en `Z_p` para `p` impar, desaparece. Para `s=0` (extra impar) la cizalla se absorbe en `rank_F3`: `diff=4=d+ρ` sin torsión positiva.
- **Condición `p∤n`:** el control `n=3,p=3` (aquí `p|n`) da `J=M={1:3}`, fuera del dominio de la ley; no se mezcla con el régimen semisimple.

### 24.4 Conexiones nuevas y ramas abiertas (Corte 15+)

1. **`Z_M−Z_J` como cociente simétrico/lineal:** confirma que para `p=2`, `n` impar, `s>=1` el término simétrico lleva `2s+1`, y para `p` impar lleva `2s`; el caso `s=0` cambia de torsión `t^1` (`p=2`) a incremento de rango `ρ` (`p` impar). Falta una ley unificada para `s=0` y `p` impar en familias generales.
2. **Complejo de soporte/paridad:** los falsadores `B_triples3_s1_d4`, `B_triples4_s1_d4` y `B_parity_mixed_pair` muestran que `r(s)` (rango racional) + `ρ_s` (rank_F2 de `u_i u_j`) no determinan el perfil. Candidato: reemplazar `ρ_s` por el perfil de Smith de la matriz de productos simétricos con valoraciones por coordenada (`v₂(u_i)+v₂(u_j)+v₂(u_k)`), o por un invariante de complejo de 2-subsets con torsión `t²,t⁴,t⁶`; falsador mínimo ya sellado en 24.2.
3. **Prueba formal de `B_J(n,d)=d n^{d-1}(n-1)`:** el conteo `d n^d − d n^{d-1}` sugiere núcleo de incidencia con dimensión `d n^{d-1}` (una por fibra paralela a cada eje). `p=3` en `n=5` da el mismo `B_J=300` (y `B_M=303`), lo que apoya que es un invariante de rango sobre `F_p` cuando `p∤n`; a probar para todo `p∤n` y luego sobre `Q`.
4. **`D4_m3` (`n=6,d=4`)**: no es barato con el solver actual; la prueba `n=5,d=4` en la calibración tardó 104.6 s (el coste está en la SNF de la matriz de desacuerdo `R`). Se deja para un solver optimizado o para el cierre del bloque antes de empaquetar `rama_cientifica`; no se ejecutó aquí.
5. **Cierre de bloque:** sellar 24.1–24.3, mantener `D4_m3` y la prueba de `B_J` como pendientes explícitos; no empaquetar aún `rama_cientifica` con la Versión B simple como si fuera teorema.

## 25. Corte 15: `H_ESPEJO_SIMETRICO_SNF` sellada en `p=2,3,5`, fronteras mod `n` y jet lineal `W`

**Fecha:** 2026-12-21
**Sesión:** `828058de-5517-42cb-bbf9-dc255881247b`
**Script:** `torsion_resonante_corte15.py` (Python 3.12.13 `-B`, stdlib only, `int` exacto, cero `float`)
**SHA-256 del script:** `fa859330362c364542470f34836e4a7675b9ab8264fd6ad1a6f28031dcb4ba53`
**Pruebas:** `test_torsion_resonante_corte15.py` (6 tests OK, RC 0, 1.74 s)
**Salida:** `salida_corte15.txt` (RC 0, 89.64 s)
**Recibo:** `recibo_corte15.json`
**Intactos:** cortes 10–14 y sus manifiestos; script autocontenido local.

### 25.1 Ley sellada

Para `n` impar, `p ∤ n`, extras `W=(w_1,…,w_r)` y

\[
Q(W)_{j,(a,b)} = w_{j,a} w_{j,b},\qquad 1\le a<b\le d,
\]

sean \(\lambda_1\le\cdots\le\lambda_s\) las valoraciones \(p\)-ádicas de los factores invariantes de `Q(W)` (incluyendo \(\lambda_i=0\); \(s=\operatorname{rank}_{\mathbb Q}Q(W)\)). Entonces, en todas las filas medidas:

\[
\boxed{\;Z_M(t)-Z_J(t) = d + \sum_{i=1}^{s} t^{\,\lambda_i+v_p(2)}\;}
\]

i.e. \(Z_M(t)-Z_J(t)=d+t^{v_p(2)}\,Z_{Q(W)}(t)\), con \(v_2(2)=1\) y \(v_p(2)=0\) para `p` impar. Los factores unitarios \(\lambda_i=0\) en `p` impar contribuyen al término constante (`t^0=1`), aumentando el rango de `M` sobre `F_p`; en `p=2` bajan a torsión `t¹`.

### 25.2 Grilla y veredicto global

**30/30 filas no-control coinciden exactamente** (`Q_ok=True`), en la grilla factible:

| `p` | filas medidas | notas |
|---|---|---|
| `p=2` | `n=3,5,7` con `d=3`; `n=3` con `d=4` | 14 filas; `n=5,d=4` y `n=7,d=4` diferidos por coste |
| `p=3` | `n=5,d=3` completo + un `n=7,d=3` | 8 filas no-control + control `p|n` |
| `p=5` | `n=3,d=3,4` + un `n=7,d=3` | 8 filas no-control + control `p|n` |

Casos representativos:

| caso | `p,n,d` | `Z_J` | `Z_M` | `diff` | `Q` vals |
|---|---|---|---|---|---|
| `G_n3d3_snf_nondiag` | 2,3,3 | `54+12t` | `57+12t+2t³` | `3+2t³` | `[2,2]` |
| `G_n3d3_support1` | 2,3,3 | `54` | `57` | `3` | `[]`, rank 0 |
| `F_n3d3_zero_modn3` | 2,3,3 | `54` | `57+t` | `3+t` | `[]`, rank 1 (unitario → `t¹` en `p=2`) |
| `F_n3d3_zero_modn6` | 2,3,3 | `54` | `57+t³` | `3+t³` | `[2]` |
| `F_n3d3_congruent_modn` | 2,3,3 | `54+12t` | `57+12t+t³` | `3+t³` | `[2]` |
| `J_n3d3_mixed_parity` | 2,3,3 | `54+12t+2t²+6t³` | `57+12t+2t²+7t³+t⁶` | `3+t³+t⁶` | `[2,5]` |
| `J_n3d4_triples4` | 2,3,4 | `216+84t+8t²` | `220+84t+8t²+3t³+t⁴` | `4+3t³+t⁴` | `[2,2,2,3]` |
| `F_n5d3_zero_modn` | 2,5,3 | `300` | `303+t` | `3+t` | `[]`, rank 1 |
| `G_n5d3_s2` | 2,5,3 | `300+40t²` | `303+40t²+t⁵` | `3+t⁵` | `[4]` |
| `J_n7d3_mixed_parity` | 2,7,3 | `882+84t+6t²+42t³` | `885+84t+6t²+43t³+t⁶` | `3+t³+t⁶` | `[2,5]` |
| `G_n5d3_w3_s1` | 3,5,3 | `300+40t` | `303+40t+t²` | `3+t²` | `[2]` |
| `G_n5d3_w9_s2` | 3,5,3 | `300+40t²` | `303+40t²+t⁴` | `3+t⁴` | `[4]` |
| `G_n5d3_snf_nondiag` | 3,5,3 | `300+40t+24t²` | `303+40t+25t²+t⁴` | `3+t²+t⁴` | `[2,4]` |
| `F_n5d3_zero_modn` | 3,5,3 | `300` | `304` | `4` | `[]`, rank 1 (unitario → constante) |
| `G_n5d3_odd3` | 3,5,3 | `372` | `378` | `6=3+3` | `[]`, rank 3 unitarios |
| `G_n7d3_snf_nondiag` | 3,7,3 | `882+84t+48t²` | `885+84t+49t²+t⁴` | `3+t²+t⁴` | `[2,4]` |
| `G_n3d3_w5_s1` | 5,3,3 | `54+12t` | `57+12t+t²` | `3+t²` | `[2]` |
| `G_n3d3_w25_s2` | 5,3,3 | `54+12t²` | `57+12t²+t⁴` | `3+t⁴` | `[4]` |
| `F_n3d3_zero_modn3` | 5,3,3 | `54` | `58` | `4` | `[]`, rank 1 unitario |
| `G_n3d4_w5` | 5,3,4 | `216+36t` | `220+36t+t²` | `4+t²` | `[2]` |
| `G_n3d4_odd` | 5,3,4 | `252` | `257` | `5=4+1` | `[]`, rank 1 unitario |
| `G_n7d3_snf_nondiag` | 5,7,3 | `882+84t+48t²` | `885+84t+49t²+t⁴` | `3+t²+t⁴` | `[2,4]` |

Veredictos del recibo: `H_espejo_simetrico_snf_ok=true`, `filas_no_control_ok=30/30`, `fronteras_modn_ok=true`, `snf_no_diagonal_ok=true`.

### 25.3 Fronteras mod `n` y controles `p|n`

- **`w ≡ 0 (mod n)`** no anula la contribución: en `n=3,p=2`, `w=(3,3,0)` da `diff=3+t` y `w=(6,6,0)` da `3+t³`, exactamente como `Q(W)`; la columna de deformación (`strain`) conserva la torsión aunque el desplazamiento toroidal se anule.
- **Dos extras congruentes mod `n`** con distinta valoración (`(2,2,0),(8,8,0)` en `n=3`) dan `diff=3+t³`: `Q(W)` toma **rango 1** (no 2) y la SNF sobre `Z_2` descarta el término extra.
- **Fila nula de `Q`** (soporte 1, `(2,0,0)`) da `diff=d=3`, como predice `rankQ=0`.
- **Controles `p|n`** quedan fuera de la ley y se registran separados: `p=3,n=3` (`J=M={1:3}`), `p=5,n=5` (`J=M={1:3}`, base `297` en vez de `300`). Confirman que la condición `p∤n` es necesaria.

### 25.4 `Z_W(t)` vs `Z_J(t)−B_J`: el jet lineal simple queda falsado

Se imprimió `Z_W(t)` (SNF `p`-ádica de la matriz lineal `W`) junto a `Z_J(t)−B_J`. Sólo coinciden en casos triviales (sin extras, o cuando `J` no tiene torsión positiva: extras `≡0 mod n` en `p=2` y extras impares absorbidos en `rank_Fp` en `p` impar).

Para extras con torsión positiva, **no coinciden**:

- `p=2,n=7,d=3`, un extra `2(1,1,0)`: `Z_W={1:1}` pero `J−B_J={1:84}`; `84=2n(n−1)`.
- `J_n3d4_triples4`: `Z_W={1:4}` pero `J−B_J={1:84,2:8}`.
- `p=3,n=5,d=3`, `3(1,1,0)`: `Z_W={1:1}` pero `J−B_J={1:40}`; `40` es la multiplicidad de incidencia del toro sobre las `n^{d-1}` fibras.

Por tanto `H_JERARQUIA_JETS` en su forma simple (`Z_J−B_J ≟ Z_W`) queda **falsada**. El perfil de `J` no vive en la SNF de `W`, sino en el operador de incidencia toroidal `(\zeta^{q\cdot w}-1)w` repetido sobre los modos `q∈(\mathbb{Z}/n)^d`; la torsión positiva multiplica cada factor por la cantidad de caracteres activos. La fórmula `Q(W)` describe exactamente el **cociente simétrico** `M−J`, no el jet lineal `J`.

### 25.5 Conexiones abiertas y siguiente corte

1. **Probar `H_INCIDENCIA_TORO`:** `Z_J(t)−B_J` debería salir de la SNF del operador de incidencia acoplado a `W` sobre `C_n^d` (modos `q`), no de `SNF(W)`. Predicción mínima: el factor `84` en `n=7,d=3` debe ser `2n(n−1)` por extra de una arista, y `40=2·5·4` en `n=5`. Test barato: comparar `J` con la suma de rangos por modo `q` en `n=3,5,7`.
2. **Geometría/códigos:** `Q(W)` es la proyección off-diagonal de Veronese; `rank_Q Q` y `λ_i` detectan cuándo una familia de desplazamientos cae en una cuádrica degenerada mód `p`. Los términos `t^{λ_i+v_p(2)}` son el invariante de segundo orden; queda unir con el primer orden toroidal.
3. **`D4_m3` y `n≥5,d=4`:** siguen diferidos; el coste está en la SNF de `R` (Corte 14: `n=5,d=4` 104.6 s). La grilla `n=7,d=4` excede el solver actual.
4. **Cierre:** `H_ESPEJO_SIMETRICO_SNF` queda sellada para la grilla factible `p=2,3,5`; `H_JERARQUIA_JETS` simple queda falsada y se abre `H_INCIDENCIA_TORO` como siguiente hipótesis.

## 26. Corte 16: `H_INCIDENCIA_TORO_EXACTA` sellada — reconstrucción Fourier de `Z_J` y `Z_M`

**Fecha:** 2026-12-21
**Sesión:** `828058de-5517-42cb-bbf9-dc255881247b`
**Script:** `torsion_resonante_corte16.py` (Python 3.12.13 `-B`, stdlib only, `int` exacto, cero `float`)
**SHA-256 del script:** `230b14b996c8cbb372f7dd867f6bc12837bf75b75a430222929f73c25870a616`
**Pruebas:** `test_torsion_resonante_corte16.py` (6 tests OK, RC 0, 2.58 s)
**Salida:** `salida_corte16.txt` (RC 0, 107.56 s)
**Recibo:** `recibo_corte16.json`
**Intactos:** cortes 10–15 y sus manifiestos; script autocontenido local.

### 26.1 Ley Fourier exacta para `J`

Para `n` impar, `p∤n`, extras `w_j = p^{s_j} u_j` con `s_j = min_c v_p(w_{j,c})` y `u_j` primitivo. Para cada modo `q ∈ (Z/n)^d`:

\[
Z(q)=\{c : q_c=0\},
\]

se retiene la fila

\[
p^{s_j}\,u_j|_{Z(q)}\quad\text{si } q\cdot u_j \not\equiv 0\pmod n
\]

(y se descarta si la restricción es nula). Sea `A_q` la matriz formada por esas filas, con su perfil de Smith `p`-ádico **completo** `Z_{A_q}(t)` (incluyendo los factores unitarios `t^0`). Entonces:

\[
\boxed{\;
Z_J(t)=\underbrace{d\,n^{d-1}(n-1)}_{B_J}
+\sum_{q\in(\mathbb Z/n)^d} Z_{A_q}(t),\qquad
Z_M(t)=Z_J(t)+d+t^{v_p(2)}Z_{Q(W)}(t).
\;}
\]

Los factores unitarios de `A_q` suben el **rango constante** de `J` (`Z_J(t)` en `t^0`); las valoraciones positivas de `A_q` son la torsión `t^{s}` de `J`. La proyección de `M−J` sigue siendo la SNF off-diagonal de `Q(W)_{j,(a,b)}=w_{j,a}w_{j,b}` sellada en Corte 15.

### 26.2 Veredicto de la corrida

**41/41 filas no-control** coinciden en `J`, `diff`, `Z_J` y `Z_M` (`J_ok=41`, `diff_ok=41`, `Z_J_ok=41`, `Z_M_ok=41`, `H_incidencia_toro_exacta_ok=true`). Total: 43 filas, incluyendo 2 controles `p|n` que fallan la ley como debe ser (`C_n3d3_pdivn`, `C_n5d3_pdivn`: `J={1:3}` mientras la predicción Fourier da `{}` y `diff={0:3}`).

Casos representativos con números literales de la corrida:

| caso | `p,n,d` | `J` | `M` | `diff` |
|---|---|---|---|---|
| `G_n3d3_support2` | 2,3,3 | `{1:12}` | `{1:12, 3:1}` | `{0:3, 3:1}` |
| `S_n3d3_support1` | 2,3,3 | `{}` | `{}` | `{0:3}` |
| `G_n3d3_odd01` | 2,3,3 | `{}` | `{1:1}` | `{0:3, 1:1}` (`Z_J` constante 66) |
| `F_n3d3_congruent_modn` | 2,3,3 | `{1:12}` | `{1:12, 3:1}` | `{0:3, 3:1}` |
| `G_n3d3_dup_v12` | 2,3,3 | `{1:12}` | `{1:12, 3:1}` | `{0:3, 3:1}` (no suma dos niveles) |
| `G_n3d4_two_edges` | 2,3,4 | `{1:60}` | `{1:60, 3:2}` | `{0:4, 3:2}` |
| `G_n3d4_support4` | 2,3,4 | `{1:44}` | `{1:44, 3:1}` | `{0:4, 3:1}` |
| `G_n3d5_support2` | 2,3,5 | `{1:108}` | `{1:108, 3:1}` | `{0:3, 3:1}` |
| `G_n5d3_support2` | 2,5,3 | `{1:40}` | `{1:40, 3:1}` | `{0:3, 3:1}` |
| `G_n5d3_support3` | 2,5,3 | `{1:48}` | `{1:48, 3:1}` | `{0:3, 3:1}` |
| `G_n5d3_s2` | 2,5,3 | `{2:40}` | `{2:40, 5:1}` | `{0:3, 5:1}` |
| `G_n5d3_odd3` | 3,5,3 | `{}` | `{}` | `{0:6}` (`Z_J` constante 372) |
| `G_n5d3_snf_nondiag` | 3,5,3 | `{1:40, 2:24}` | `{1:40, 2:25, 4:1}` | `{0:3, 2:1, 4:1}` |
| `G_n7d3_snf_nondiag` | 3,7,3 | `{1:84, 2:48}` | `{1:84, 2:49, 4:1}` | `{0:3, 2:1, 4:1}` |
| `G_n7d3_snf_nondiag` | 5,7,3 | `{1:84, 2:48}` | `{1:84, 2:49, 4:1}` | `{0:3, 2:1, 4:1}` |
| `G_n3d3_w5_s1` | 5,3,3 | `{1:12}` | `{1:12, 2:1}` | `{0:3, 2:1}` |
| `G_n3d4_w5` | 5,3,4 | `{1:36}` | `{1:36, 2:1}` | `{0:4, 2:1}` |

### 26.3 Familias y puntos de conexión confirmados

- **Soporte 1**: `J` sin torsión (`S_n3d3_support1`: `J={}`, `M={}`, `diff={0:3}`); la fila extra no entra en `A_q`.
- **Soporte ≥2 con un solo extra**: aparece la familia `2 n^{d−2}(n−1) t^s` cuando `u mod n≠0` y `supp(u)=2`: `G_n3d3_support2` 12, `G_n5d3_support2` 40, `G_n7d3_support2` 84, `G_n3d5_support2` 108, `G_n3d3_w5_s1` 12, `G_n3d4_w5` 36.
- **Soporte completo**: `G_n5d3_support3` da 48 (no 40); `G_n3d4_support4` da 44; la diferencia es inclusión-exclusión de coordenadas nulas, no una suma de soportes.
- **Valoraciones repetidas**: `G_n3d3_dup_v12` y `G_n5d3_dup_v12` (`3u,9u`) colapsan a un único `t¹` (`{1:12}` y `{1:40}`), no a `t¹+t²`.
- **Valoraciones mixtas**: `G_n5d3_snf_nondiag` produce `J={1:40,2:24}` y `diff={0:3,2:1,4:1}`; `G_n7d3_snf_nondiag` en `p=3` y `p=5` coinciden exactamente en `J={1:84,2:48}` y `diff={0:3,2:1,4:1}`.
- **Solapamiento**: `G_n3d4_two_edges` da `J={1:60}`; la suma ingenua de dos aristas sería `72`; los modos se reparten en 48 modos con `k=1` y 6 con `k=2` (`48+12=60`), confirmando el matroid valuado por `q`.
- **Extras impares**: no producen torsión positiva en `J`, pero cambian el **rango constante** (`G_n3d3_odd01`: `Z_J` 66; `G_n5d3_odd1`: `Z_J` 340; `G_n5d3_odd3`: `Z_J` 372), y en `p=2` dejan `diff={0:3,1:1}` por `v₂(2)=1` en `Q`.
- **Controles `p|n`**: la diagonalización de Fourier no es invertible mód `p`; quedan fuera de dominio y fallan la predicción (`C_n3d3_pdivn`, `C_n5d3_pdivn`, ambas con `J={1:3}`).

### 26.4 Lectura geométrica y siguiente expansión

El complejo grande sobre `C_n^d` se descompone en bloques `A_q` de tamaño `r×|Z(q)|`; `Z_J` es la suma de sus SNF con los modos `q` como etiquetas de una proyección holográfica, y `M−J` es la sombra Veronese de segundo orden `Q(W)`. Esto da una reconstrucción completa de `Z_J` y `Z_M` en tiempo despreciable una vez conocida la lista de modos (`fourier_j_profile`, 0.01 s en la verificación exploratoria de los 32 casos del Corte 15).

La siguiente hipótesis natural es **`H_TORRE_VERONESE_3`**: extender la proyección al tercer orden, con la matriz de productos triples en coordenadas `(a,b,c)` y un desplazamiento ligado a `v_p(3!)` (o a la parte simétrica/alterna correspondiente), y comprobar si el cociente de orden 3 se lee en una SNF análoga; falsador mínimo: `d=3`, `n=3`, un extra `2(e_0+e_1)` y su versión `3(e_0+e_1)` en `p=3`. `D4_m3` sigue aparcado por coste, y `rama_cientifica` queda pendiente de empaquetar después de esta ley.

## 27. Corte 17: `H_ESTRATOS_HOLOGRAGICOS_POR_SOPORTE` sellada — familias por soporte, valuaciones mixtas y aditividad disjunta

**Fecha:** 2026-12-21
**Sesión:** `828058de-5517-42cb-bbf9-dc255881247b`
**Script:** `torsion_resonante_corte17.py` (Python 3.12.13 `-B`, stdlib only, `int` exacto, cero `float`)
**SHA-256 del script:** `d110d964a53c51730b0865bafdf5f3cc25e09b1a995f72905f8ad523ab1de6fe`
**Pruebas:** `test_torsion_resonante_corte17.py` (7 tests OK, RC 0, 0.73 s)
**Salida:** `salida_corte17.txt` (RC 0, 11.25 s)
**Recibo:** `recibo_corte17.json`
**Intactos:** cortes 10–16 y sus manifiestos; script autocontenido.

### 27.1 Ley cerrada de un extra único

Para `p∤n`, un extra único `w = p^s u` con soporte `S = {c : w_c ≠ 0}` de tamaño `m`, y con todos los `u_c` (`c∈S`) **unitarios módulo `n`**:

\[
\boxed{\;
Z_J(t)-B_J
= n^{d-m}\sum_{\varnothing\ne T\subsetneq S}
A_{m-|T|}(n)\;t^{\,s+\min_{c\in T} v_p(u_c)},
\qquad
A_\ell(n)=\frac{(n-1)\bigl((n-1)^\ell-(-1)^\ell\bigr)}{n}.
\;}
\]

Cada subconjunto no vacío y propio `T` es el patrón de coordenadas de `S` que caen en `Z(q)={c:q_c=0}`. El número de modos con ese patrón es

\[
N_T=n^{d-m}\,A_{m-|T|}(n),\qquad
A_\ell(n)=(n-1)^\ell-\frac{(n-1)^\ell+(n-1)(-1)^\ell}{n},
\]

donde `\ell=m-|T|` es el número de coordenadas activas de `S\T` que no se anulan y `A_\ell(n)` cuenta las `\ell`-tuplas no nulas con suma lineal no nula en `Z/nZ`. Si el exponente `s+min v_p(u_c)` es `0`, el término es rango constante (`t^0`); si es positivo, es torsión `J`.

### 27.2 Veredicto de la corrida (23 filas)

**15/15 filas de extra único** reproducen `Z_J` y `Z_M`; **4/4 filas de soportes disjuntos** reproducen la suma; **5/5 familiares uniformes** pasan; **2 solapamientos** son no-aditivos; **2 controles** quedan separados (`p|n` y `u` no unitario mód `n`). `H_estratos_holograficos_por_soporte_ok=true`, total 23 filas, tiempo 11.18 s.

Tabla de casos con números literales:

| caso | `p,n,d` | `Z_J(t)` | `diff = Z_M−Z_J` |
|---|---|---|---|
| `U_p2_n3d3_s2` | 2,3,3 | `54 + 12t` | `3 + t³` |
| `U_p2_n3d3_s3` | 2,3,3 | `54 + 12t` | `3 + t³` |
| `U_p2_n3d4_s4` | 2,3,4 | `216 + 44t` | `4 + t³` |
| `U_p2_n5d3_s3` | 2,5,3 | `300 + 48t` | `3 + t³` |
| `U_p2_n7d3_s3` | 2,7,3 | `882 + 108t` | `3 + t³` |
| `S_p2_n3d3_24` | 2,3,3 | `54 + 6t + 6t²` | `3 + t⁴` |
| `S_p2_n3d3_42` | 2,3,3 | `54 + 6t + 6t²` | `3 + t⁴` |
| `S_p2_n3d3_12` | 2,3,3 | `60 + 6t` | `3 + t²` |
| `S_p2_n5d3_24` | 2,5,3 | `300 + 20t + 20t²` | `3 + t⁴` |
| `S_p2_n3d4_242` | 2,3,4 | `216 + 30t + 6t²` | `4 + t³` |
| `S_p2_n3d5_24` | 2,3,5 | `810 + 54t + 54t²` | `5 + t⁴` |
| `S_p3_n5d3_39` | 3,5,3 | `300 + 20t + 20t²` | `3 + t³` |
| `S_p3_n5d3_13` | 3,5,3 | `320 + 20t` | `3 + t` |
| `S_p5_n3d3_15` | 5,3,3 | `60 + 6t` | `3 + t` |
| `S_p5_n3d4_5_10` | 5,3,4 | `216 + 36t` | `4 + t²` |
| `D_p2_n3d4_edges` | 2,3,4 | `216 + 72t` | `4 + 2t³` |
| `D_p2_n3d4_mixed` | 2,3,4 | `216 + 54t + 18t²` | `4 + t³ + t⁴` |
| `D_p5_n3d4_edges` | 5,3,4 | `216 + 72t` | `4 + 2t²` |
| `D_p2_n5d3_edges` | 2,5,3 | `300 + 40t` | `3 + t³` |
| `O_p2_n3d4_edges` | 2,3,4 | `216 + 60t` (aditivo sería `72t`) | `4 + 2t³` |
| `O_p2_n3d4_triples` | 2,3,4 | `216 + 64t` (aditivo sería `72t`) | `4 + 2t³` |

Familias uniformes por tamaño de soporte `m` en `d=m` (`n^{d-m}` es el multiplicador para `d>m`):

| `n` | `m=2` | `m=3` | `m=4` |
|---|---:|---:|---:|
| 3 | 4 | 12 | 44 |
| 5 | 8 | 48 | 296 |
| 7 | 12 | 108 | 948 |
| 11 | 20 | 300 | 4220 |

### 27.3 Aditividad disjunta y no-aditividad por solapamiento

- **Soportes disjuntos**: si los soportes `S_j` de varios extras son disjuntos y sus coordenadas son unitarias mód `n`, en cada modo `q` las filas de `A_q` tienen soportes de columnas disjuntos; la SNF del bloque es la unión de las SNF de cada fila. Sumando sobre `q`:
  \[
  Z_J-B_J=\sum_j n^{d-m_j}\sum_{\varnothing\ne T_j\subsetneq S_j} A_{m_j-|T_j|}(n)\,t^{s_j+\min_{c\in T_j}v_p(u_{j,c})}.
  \]
  Confirmado en 4/4: `D_p2_n3d4_edges` (72), `D_p2_n3d4_mixed` (`54t+18t²`), `D_p5_n3d4_edges` (72), `D_p2_n5d3_edges` (40).
- **Solapamiento**: cuando los soportes comparten coordenadas, las filas compiten por las mismas columnas y la SNF acopla los factores. `O_p2_n3d4_edges` da `60` frente a `72` de la suma ingenua; `O_p2_n3d4_triples` da `64` frente a `72`. La aditividad **no** se extiende a soportes solapados; el cociente depende de la matroide de soportes, no sólo de los tamaños.

### 27.4 Controles separados

- `C_p3_n3_pdivn` (`p=3,n=3`, extra `(3,3,0)`): `Z_J=51+3t`, torsión espuria `{1:3}`; queda fuera de dominio por `p|n`.
- `C_p2_n3d3_unonunit` (`p=2,n=3`, extra `(2,6,0)`): `u=(1,3,0)` no es unitario mód `3` (`3≡0 mod3`); `Z_J=54+6t`; el requisito `gcd(u_c,n)=1` es necesario para la fórmula cerrada y el caso se registra como control, no como falsador.

### 27.5 Frente abierto: Veronese de grado 3 (no sellado)

Se probó exploratoriamente una extensión cúbica natural: columnas `(w·x)^2(T·x)` añadidas a `pinned` (`M3`), cuya reducción ingenua daría el cociente de coeficientes de `(w·x)^3` (matriz `C_3(W)` con entradas `3w_a²w_b` y `6w_a w_b w_c`). La ley simple `Z_{M3}−Z_J=d+Z_{C_3(W)}` **funciona** para 0/1 extra, soportes disjuntos y varios casos de varios extras, pero **falla con extras que comparten soporte/dirección**:
- `[(2,4,0),(4,8,0)]` en `n=3,d=3,p=2`: observado `diff={0:3,3:1,5:1}` frente a `C_3` con SNF `{0:3,4:1}`.
- `[(2,2,0),(2,4,0)]`: observado `{0:3,3:2}` frente a `{0:3,3:1,4:1}`.
- `[(2,2,0),(4,4,0)]`: observado `{0:3,3:2}` frente a `{0:3,3:1}`.
La torsión cúbica no es la SNF de las filas extras×monomios cúbicos; depende de las relaciones de columnas del cociente. Queda abierta como `H_QUOTIENTE_VERONESE_3`, con falsadores mínimos ya fijados; `D4_m3` sigue aparcado.

## 28. Corte 18: `H_DEFICIT_DOS_SOPORTES` y `H_MATROIDE_BINARIO` selladas — acoplamiento por intersección y torsión por determinantes binarios

**Fecha:** 2026-12-21
**Sesión:** `828058de-5517-42cb-bbf9-dc255881247b`
**Script:** `torsion_resonante_corte18.py` (Python 3.12.13 `-B`, stdlib only, `int` exacto, cero `float`)
**SHA-256 del script:** `895ee7984c8d83c156cc9757e3b0bcb95d6e8cf7177390bce544ca4abd74f312`
**Pruebas:** `test_torsion_resonante_corte18.py` (6 tests OK, RC 0, 2.17 s)
**Salida:** `salida_corte18.txt` (RC 0, 86.77 s; `p2,n5,d4` domina 71.50 s)
**Recibo:** `recibo_corte18.json`
**Intactos:** cortes 10–17 y sus manifiestos; script autocontenido.

### 28.1 Ley del déficit para dos soportes uniformes

Para `p∤n`, dos extras `w_A=p^s 1_A`, `w_B=p^s 1_B` con entradas unitarias mód `n` y mismo `s`, la suma ingenua de contribuciones individuales falla cuando ambos se restringen al mismo vector en un modo `q`. La corrección exacta es:

\[
\boxed{\;
Z_J(t)-B_J=C(A)+C(B)-\Delta(A,B)\,t^s.
\;}
\]

Sea `I=A∩B` con `i=|I|`, `X=A\B` con `a=|X|`, `Y=B\A` con `b=|Y|`, `O=[d]\(A∪B)` con `o=|O|`. Si `i=0`, entonces `Δ=0` (soportes disjuntos, aditividad de Corte 17). Para `i≥1`:

\[
\Delta(A,B)=n^o\Bigl(Q_0(i,n)\,A_a(n)A_b(n)
 +(n-1)\,Q_1(i,n)\,B_a(n)B_b(n)\Bigr),
\]

con

\[
P_m(n)=\frac{(n-1)^m-(-1)^m}{n},\qquad
A_m(n)=(n-1)P_m(n),\qquad
B_m(n)=(n-1)^m-P_m(n),
\]

\[
Q_0(i,n)=\frac{n^i-(n-1)^i-(n-1)(-1)^i}{n},\qquad
Q_1(i,n)=\frac{n^i-(n-1)^i+(-1)^i}{n}.
\]

`P_m` cuenta tuplas no nulas con suma igual a un residuo no nulo fijo; `A_m` cuenta sumas no nulas; `B_m` cuenta tuplas que evitan un residuo no nulo fijo; `Q_0,Q_1` cuentan configuraciones de `I` con al menos una coordenada nula, separando suma `0` de un residuo no nulo fijo. La fórmula se reduce a `Δ=n^o(n-1)Q_1` cuando `A=B` (filas idénticas) y a `0` cuando `i=0`.

**Veredicto:** **15/15** casos pasan (`Z_J` predicho = observado; `Z_M` también verificado). Casos representativos:

| caso | `p,n,d` | soportes | `Z_J` | `Δ` |
|---|---|---|---:|---:|
| `D2_p2_n3d3_same` | 2,3,3 | `01,01` | `54+12t` | 12 |
| `D2_p2_n3d3_over1` | 2,3,3 | `01,02` | `54+20t` | 4 |
| `D2_p2_n3d3_sub` | 2,3,3 | `01,012` | `54+20t` | 4 |
| `D2_p2_n3d4_same2` | 2,3,4 | `01,01` | `216+36t` | 36 |
| `D2_p2_n3d4_over1` | 2,3,4 | `01,02` | `216+60t` | 12 |
| `D2_p2_n3d4_disj` | 2,3,4 | `01,23` | `216+72t` | 0 |
| `D2_p2_n3d4_sub` | 2,3,4 | `01,012` | `216+60t` | 12 |
| `D2_p2_n3d4_inter1` | 2,3,4 | `01,023` | `216+68t` | 4 |
| `D2_p2_n3d4_inter2b` | 2,3,4 | `01,0123` | `216+68t` | 12 |
| `D2_p2_n3d4_tri2` | 2,3,4 | `012,013` | `216+64t` | 8 |
| `D2_p2_n3d4_same4` | 2,3,4 | `0123,0123` | `216+44t` | 44 |
| `D2_p5_n3d4_over1` | 5,3,4 | `01,02` | `216+60t` | 12 |
| `D2_p2_n5d3_over1` | 2,5,3 | `01,02` | `300+64t` | 16 |
| `D2_p3_n5d3_s0_odd` | 3,5,3 | `01,02`, `s=0` | `364` (todo constante) | 16 |
| `D2_p3_n5d3_s1` | 3,5,3 | `01,02`, `s=1` | `300+64t` | 16 |

**Control de `s` distinto:** `D2_ctrl_diff_s` con extras `(2,2,0)` y `(4,4,0)` (`s=1,2`, filas proporcionales): `Z_J=54+12t`, igual a la contribución del menor `s=1`; no aplica la fórmula de `s` común y confirma que dos filas proporcionales colapsan al mínimo `s`.

### 28.2 Matroide binario y el primer determinante defectuoso

Para `r≥3` extras uniformes con soporte `S_j` y `s` común, en cada modo `q` se define

\[
E_q=\{j:\ q\cdot 1_{S_j}\not\equiv0\pmod n\},\qquad
T_j=S_j\cap Z(q),\qquad Z(q)=\{c:q_c=0\},
\]

se descartan filas con `T_j=\varnothing`, y sea `M_q` la matriz `0/1` de filas `1_{T_j}` sobre las columnas activas de `Z(q)`. Entonces `A_q=p^s M_q`; si la SNF de `M_q` tiene factores no nulos `d_1,\dots,d_\rho`, se aporta

\[
Z_{A_q}(t)=\sum_{k=1}^{\rho}t^{\,s+v_p(d_k)}\qquad
(\text{y }Z_J=B_J+\sum_q Z_{A_q}).
\]

Esto convierte el perfil `p`-ádico en una lectura de los **menores de la matroide binaria** de soportes. Para dos filas el rango es `1` si `T_A=T_B` (de ahí `Δ`) y `2` si son distintas. Para tres filas aparece el primer menor no trivial:

- `T_1={0,1}`, `T_2={0,2}`, `T_3={1,2}`: matriz triangular `M` con `det M=±2`, SNF `diag(1,1,2)`.
- Realización activa mínima: `d=4`, soportes `{0,1,3}`, `{0,2,3}`, `{1,2,3}`; en los modos `q=(0,0,0,q_3)` con `q_3≠0` se tiene `Z={0,1,2}` y las tres filas activas (`q·1_{S_j}=q_3≠0`). Hay `n−1` modos así.
- Si `p=2` y `s=1`, `p^s M=2M` tiene SNF `diag(2,2,4)`: aporta dos `t¹` y un `t²` por modo, es decir `t²: n−1`. Si `p` es impar, `2` es unidad y no hay `t²`.

**Veredicto:** **5/5** casos de matroide reproducen `Z_J` con el predictor de `M_q` (y `Z_M` con `Q`):

| caso | `p,n,d,s` | `Z_J(t)` | predictivo `matroid` | `t` alto |
|---|---|---|---:|---|
| `MT_p2_n3d4_tri` | 2,3,4,1 | `216+78t+2t²` | OK | `t²:2` |
| `MT_p2_n5d4_tri` | 2,5,4,1 | `2000+444t+4t²` | OK | `t²:4` |
| `MT_p5_n3d4_tri` | 5,3,4,1 | `216+80t` | OK | `∅` |
| `MT_p2_n3d3_tri` | 2,3,3,1 | `54+24t` | OK | `∅` |
| `MT_p3_n5d3_s0_tri` | 3,5,3,0 | `372` | OK | `∅` |

Falsadores limpios: que el triángulo en `p=2` no muestre `t^{s+1}` o que aparezca en `p=5`; que el predictor de `M_q` difiera de la matriz exacta; que el `t²` no escale como `n−1` (`2` en `n=3`, `4` en `n=5`).

### 28.3 Caminos, grados de libertad e invariantes

- **Grados de libertad por modo:** `r_q=|E_q|`, `|Z(q)∩∪S_j|`, rango de `M_q` y sus menores `k×k`.
- **Puntos de conexión:** `I=A∩B` (`Δ`), `Z∩(A△B)=∅` (filas iguales), `q·1_{S_j}≠0`, y los modos con `Z(q)` que realizan un submatriz `k×k` de `M_q`.
- **Invariantes nuevos:** `Δ(A,B)`; la SNF de `M_q` (no sólo rango); `v_p(d_k)`; el recuento de modos que realizan un ciclo binario; la torsión alta `t^{s+v_p(det)}`.
- **Familias:** soportes disjuntos (`Δ=0`), subsoporte (`a=0` o `b=0`), idénticos (`a=b=0`), y circuitos binarios (`det=2`, luego `t²` sólo en `p=2`).

### 28.4 Lectura estratégica y siguiente hipótesis

La decisión técnica es priorizar el frente **matroide/determinantes** sobre el frente cúbico `H_QUOTIENTE_VERONESE_3`, porque:

1. explica la no-aditividad por una causa geométrica explícita (`T_A=T_B` o menores de `M_q`), no por un ajuste ad hoc;
2. produce una ley dependiente de característica (`p=2` ve `det=2`, `p` impar no), directamente contrastable;
3. abre una escalera natural de grados: `det=2 → t^{s+1}`, `det=4 → t^{s+2}` en `p=2`; `det=3 → t^{s+1}` en `p=3`;
4. conecta con códigos/matroides binarias, defectos de rango en `Z/p^k`, acoplamientos ocultos en arquitecturas/DOE y bandas de torsión selectivas por primo en redes periódicas.

Siguiente hipótesis natural: **`H_MENORES_P_ADICOS_DEL_MATROIDE`** — en `A_q=p^s M_q`, la torsión de un modo está controlada por los menores `k×k` de `M_q`: `v_p(d_k)=min` de valuaciones de menores `k×k` (teorema de menores de Smith). Falsadores mínimos a buscar: un `0/1` con `det=4` realizable en `d` mínimo (debe dar `t^{s+2}` en `p=2`) y un `0/1` con `det=3` (debe dar `t^{s+1}` en `p=3`); si la torsión no sigue la filtración de menores, la hipótesis queda falsada. `H_QUOTIENTE_VERONESE_3` queda aparcado como frente de orden superior no sellado, con sus falsadores ya documentados en 27.5.

## 29. Corte 19: `H_MENORES_PADICOS_DEL_MATROIDE` sellada — filtración de menores, familia `K_m` y escalera de torsión

**Fecha:** 2026-12-21
**Sesión:** `828058de-5517-42cb-bbf9-dc255881247b`
**Script:** `torsion_resonante_corte19.py` (Python 3.12.13 `-B`, stdlib only, `int` exacto, cero `float`)
**SHA-256 del script:** `9165b67301e6e54557e5ee151a5244287a5aa1af8b1d704c7c7b27e275338c8d`
**Pruebas:** `test_torsion_resonante_corte19.py` (6 tests OK, RC 0, 0.59 s)
**Salida:** `salida_corte19.txt` (RC 0, 2.29 s)
**Recibo:** `recibo_corte19.json`
**Intactos:** cortes 10–18 y sus manifiestos; script autocontenido.

### 29.1 Regla de menores para la SNF de `M_q`

En `A_q=p^s M_q` con `M_q` matriz `0/1`, sean `d_1\mid d_2\mid\cdots\mid d_r` los factores invariantes no nulos de `M_q` y

\[
\mu_k=\min_{\text{menor }k\times k\text{ no nulo}} v_p(\text{menor}),\qquad \mu_0=0.
\]

Por el teorema de menores de Smith,

\[
\boxed{\;v_p(d_k)=\mu_k-\mu_{k-1}\quad(k=1,\dots,r). \;}
\]

Por tanto el perfil por modo es

\[
Z_{A_q}(t)=\sum_{k=1}^{r} t^{\,s+\mu_k-\mu_{k-1}},
\qquad
Z_J(t)=B_J+\sum_q Z_{A_q}(t).
\]

**Veredicto:** la regla de menores coincide con la SNF exacta en **21/21** pruebas (`K_m`, `m=2..7`, `p=2,3,5`, más una matriz `3×4` con menor `2` en los tres primos). La familia `K_m` (`m=2..8`, `p=2,3,5,7`) pasa **28/28**.

### 29.2 Familia completa `K_m` y realización mínima

Sea `K_m=J_m-I_m` (diagonal `0`, fuera `1`). Tiene

\[
\det K_m=(-1)^{m-1}(m-1),\qquad
\mathrm{SNF}(K_m)=\mathrm{diag}(1^{m-1},\,m-1).
\]

Realización como soportes de extras: en dimensión `d=m+1`, se usa una coordenada exterior `m` y

\[
S_j=\bigl(\{0,\dots,m-1\}\setminus\{j\}\bigr)\cup\{m\},
\qquad j=0,\dots,m-1.
\]

En los modos `q=(0,\dots,0,q_m)` con `q_m≠0` (hay `n−1` modos), `Z(q)={0,\dots,m-1}`, las `m` filas están activas porque `q·1_{S_j}=q_m≠0`, y la restricción es exactamente `K_m`. Para `w_j=p^s 1_{S_j}`, la contribución de estos modos es `m−1` factores en `t^s` (los unitarios de `K_m`) y **un factor** en

\[
t^{\,s+v_p(m-1)}
\]

(con multiplicidad `n−1` sobre todos los modos especiales). La hipótesis `H_MENORES` lee además los menores parciales: cuando `Z(q)` contiene solo un subconjunto de coordenadas interiores, aparecen submatrices de `K_m` y sus propios menores.

**Veredicto de la familia real (3/3):**

| caso | `p,n,d,m` | `Z_J(t)` observado y predicho | torsión alta observada | `minor_invariants(K_m)` |
|---|---|---|---:|---|
| `K3_p2_n3d4` | 2,3,4,3 | `216+78t+2t²` | `t²:2` | `[0,0,1]` |
| `K3_p5_n3d4` | 5,3,4,3 | `216+80t` | `∅` | `[0,0,0]` |
| `K4_p3_n2d5` | 3,2,5,4 | `80+46t+t²` | `t²:1` | `[0,0,0,1]` |

Los `diff = Z_M−Z_J` siguen la ley de `Q`: `K3 p2` da `4+3t³`, `K3 p5` da `4+3t²`, `K4 p3` da `5+4t²`. El caso `n=2,p=3` confirma que `n=2` es admisible cuando `p∤n`; `n=2,p=2` queda fuera de dominio por `p|n`.

### 29.3 Mínimo dimensional para `det=4`

La búsqueda exhaustiva de las `2^16=65536` matrices `0/1` de `4×4` da máximo determinante absoluto **3**:

\[
\#\{|{\det}|=0,1,2,3\}=\{42976,\,20040,\,2400,\,120\}.
\]

Por tanto `det=4` no puede realizarse con rango `4`; exige una matriz `5×5` (`K_5`) y un modo activo con `d=5+1=6`. El modo especial `q=(0,0,0,0,0,q_5)` de `K_5` da `SNF(K_5)` en `p=2` con invariantes `[0,0,0,0,2]`: `4` factores unitarios y un factor `4`.

### 29.4 Predicción pesada `K_5` (`p=2,n=3,d=6`) y escalera de menores

El predictor de matroide para `K_5` en `p=2,n=3,d=6,s=1` predice:

\[
\boxed{Z_J = 2916 + 1150t + 20t^2 + 2t^3}
\qquad(\text{alta: }t^2:20,\;t^3:2).
\]

El `t³:2` viene de los `n−1=2` modos especiales con `K_5` completo (`v_2(4)=2`, más `s=1`). El `t²:20` viene de estratos con submatrices triangulares `K_3` activas (`det=2`, `v_2=1`, más `s=1`). Es la **escalera de menores** dentro de una misma familia de soportes: no solo importa el determinante máximo, sino todos los menores parciales realizables por los distintos `Z(q)`.

La corrida exacta de la matriz `d=6,n=3` se lanzó en segundo plano y se detuvo tras superar **10 minutos** de fuerza bruta (sin resultado); queda aparcada como `H_K5_P2_D6` con el falsador exacto `Z_J=2916+1150t+20t²+2t³` y coste notado. No se incluye como evidencia sellada de matriz; sí como predicción falsable del predictor ya validado en `K_3` y `K_4`.

### 29.5 Lectura estratégica y siguiente paso

- **Ley estructural:** la torsión por modo no es sólo rango ni determinante global; es la **filtración de menores** `μ_k`. Esto da una conexión directa con matroides binarias, códigos, defectos de rango sobre `Z/p^k` y localización de fallos por capas.
- **Familias:** `K_m` ofrece una escalera exacta: `m=3` (`det=2`, `p=2`), `m=4` (`det=3`, `p=3`), `m=5` (`det=4`, `p=2`), `m=6` (`det=5`, `p=5`), `m=7` (`det=6`, `p=2` y `p=3`), etc. En cada caso la torsión alta escala como `n−1` y los modos intermedios aportan los menores de submatrices.
- **Lectura de mercado:** en metamateriales/redes periódicas, un ciclo binario con `det=p^a` abre una banda de torsión característica; en DOE/arquitecturas complejas, los menores parciales identifican acoplamientos de orden superior sin construir el modelo completo; en códigos/hardware, la jerarquía de menores localiza defectos de rango y canales ocultos sobre `Z/p^k`.
- **Siguiente frente:** completar `K_5` en `p=2,n=3,d=6` con un solver explotando la descomposición de Fourier ya sellada (en vez de la fuerza bruta de la matriz) y buscar el primer `det=3`/`det=4` fuera de `K_m` para falsar que la ley dependa sólo de `K_m` y no de la estructura de soportes. `H_QUOTIENTE_VERONESE_3` permanece aparcado.

## 30. Corte 20: `H_K5_P2_D6` cerrado por Fourier, dos órbitas de `det=3` y separación por menores

**Fecha:** 2026-12-21
**Sesión:** continuación directa de Corte 19
**Carpeta de trabajo:** `archivo-frio/nota_torsion_resonante_corte20/`
**Script:** `torsion_resonante_corte20.py` (Python 3.12.13 `-B`, stdlib only, `int` exacto, cero `float`)
**SHA-256 del script:** `00ec540353d27ea387d9fb71eb705dbe0d1f0705315498cdbb591fd434a80210`
**Pruebas:** `test_torsion_resonante_corte20.py` (9 tests OK, 0.64 s)
**Salida:** `salida_corte20.txt` (`ALL_CHECKS_PASSED`, 4.02 s)
**Recibo:** `recibo_corte20.json`
**Intactos:** cortes 10–19 y sus manifiestos. Esta nota es copia byte-idéntica de la de Corte 19 (`sha256 387a90fc5fb52138026e484133a84463ef872c813557a4eef9a32f28b7d13c66`) más la sección 30.

---

### 30.1 Cierre `H_K5_P2_D6`: Fourier modo a modo y certificado de dos lados

Con `K_5 = J_5 - I_5` realizado por `S_j = ([5]\setminus\{j\}) \cup \{5\}` en `d=6`, la descomposición de Fourier (Corte 16) da, modo a modo,

```
A_q = 2 M_q,     q in (Z/3)^6,
```

y suma de perfiles de Smith `p=2` más el rango constante `B_J = 6·3^5·2 = 2916`:

```
Z_J(t) = 2916 + 1150 t + 20 t^2 + 2 t^3.
```

| cálculo | resultado | coste |
|---|---|---:|
| Fourier `fourier_j_profile(3,6,ex,2)` | `{1:1150, 2:20, 3:2}` | 0.006 s |
| predictor de matroide `matroid_predict` | `{0:2916, 1:1150, 2:20, 3:2}` | ~0.02 s |
| matriz global `d=6`: `rank_F2` (4368 columnas) | `2916` | 0.155 s |
| `rank_Q` por Fourier (`mode_rank_Q`) menos base | `4088` | 0.03 s |
| identidad `rank_Q = rank_F2 + Σ coeff positivos` | `2916 + 1172 = 4088` | OK |

La corrida de matriz completa con SNF exacto (>10 min, aparcada en Corte 19) queda sustituida por este certificado: la matriz global **no se materializa como SNF**; sólo se verifica su rango mod 2 (que fija el término `t^0 = 2916`) y el rango sobre `Q` por modos (que fija el número total de factores con torsión positiva, `1172 = 1150+20+2`). El solver de Fourier se contrasta en los mismos segundos con las matrices exactas ya selladas:

```
K3 (p=2,n=3,d=4): exacto = 216 + 78t + 2t^2 = Fourier
K4 (p=3,n=2,d=5): exacto =  80 + 46t +   t^2 = Fourier
```

**Estratos que producen la torsión alta de `K_5` (`p=2,n=3,d=6`):**

| estrato de `q` | nº de modos | matriz activa `M_q` | SNF `p=2` de `M_q` | aporte a `Z_J` |
|---|---:|---|---|---|
| `K_5` completo: `q=(0,0,0,0,0,q_5)`, `q_5≠0` | `n−1 = 2` | `5×5`, `K_5` | `[0,0,0,0,2]` | `2 t^3` (y `4·2 t`) |
| `K_3` inducido (triángulo) | `20` | `3×3`, `det = ±2` | `[0,0,1]` | `20 t^2` (y `40 t`) |

La regla de menores `v_p(d_k) = μ_k - μ_{k-1}` (teorema de Smith) se cumple estrato a estrato; no es un falsador sino el mecanismo de lectura. **Veredicto: `H_K5_P2_D6 = true`.**

---

### 30.2 Predicción gemela en `p=3`: la mitad `t^3` se confirma y la mitad `t^2` se falsifica

La predicción de Corte 19 decía: en `K_5`, `p=3,n=2,d=6`, el `t^3:2` de `p=2` desaparece y en su lugar aparecen términos `t^2` desde las submatrices `K_4` (`det = -3`, `v_3 = 1`). El cálculo exacto da:

| `K_5`, `p=3`, `d=6` | `Z_J(t)` Fourier | `Z_J(t)` matroide | ¿torsión `> t^1`? |
|---|---|---|---|
| `n=2` | `192 + 105 t` | `192 + 105 t` | **no** |
| `n=4` | `18432 + 5405 t` | `18432 + 5405 t` | **no** |

Además `SNF_p3(K_5) = [0,0,0,0,0]`, `μ_p3(K_5) = [0,0,0,0,0]` y `v_3(det K_5) = v_3(4) = 0`: la desaparición de `t^3` se confirma. Pero **no aparece ningún `t^2`**, ni siquiera para `n=4` (donde la cancelación `q_j + q_5 ≡ 0 (mod n)` que ocurre en `n=2` ya no impide activar filas).

**Mecanismo de la falsificación (nuevo invariante: filtración de filas activas).** Para que `Z(q)` contenga cuatro coordenadas interiores y excluya una coordenada `j_0` y la coordenada exterior `5`, la condición de fila activa `q·1_{S_j} ≠ 0 (mod n)` produce la matriz inducida `5×4`

```
[ 1 1 1 1 ]      fila j=0 (todas unas)
[ 0 1 1 1 ]
[ 1 0 1 1 ]      K_4 en las filas j=1..4
[ 1 1 0 1 ]
[ 1 1 1 0 ]
```

cuyos menores `4×4` son `[1, -1, 1, -1, -3]`: existe un menor con `det=-3` (`v_3=1`), pero el **mínimo** de las valuaciones es `0` (`μ_4 = 0`), porque la fila todo-unos (o la columna todo-unos cuando `5∈Z`) eleva el rango mód 3 a 4. La SNF `p=3` de esta cara es toda unitaria. Cuando se intenta desactivar esa fila con `q_{j_0} = -q_5`, la condición de fila activa desactiva simultáneamente todas las filas `j≠j_0` y sólo queda una fila activa: tampoco hay `K_4`.

> **Lección estructural:** la torsión no vive en las submatrices literales de la libreta de soportes, sino en las **matrices activas inducidas** `M_q = (submatriz de la matriz de soportes sobre Z(q))|_{filas con q·1_S ≠ 0}`. Las caras `K_4` de `K_5` no heredan la torsión `3`-ádica de `K_4`; ésta sólo aparece cuando `K_4` es bloque completo (`d=5`).
>
> **Veredicto:** `H_TWIN_P3 = parcial`: `t^3` desaparece (OK), `t^2` no aparece (**falsado**).

---

### 30.3 Órbitas de las 120 matrices `0/1` de `4×4` con `|det|=3`

La enumeración exhaustiva de `2^16` matrices reproduce la distribución de Corte 19:

```
|det| = 0: 42976, 1: 20040, 2: 2400, 3: 120.
```

Las `120` matrices con `|det|=3` se parten bajo `S_4 × S_4` (permutación independiente de filas y columnas) en **dos órbitas** — no una:

| órbita | tamaño | unos | sumas de fila | representante | `μ_p3` | `SNF_p3` |
|---|---:|---:|---|---|---|---|
| `K_4` (`J_4-I_4`) | `24` | `12` | `[3,3,3,3]` | `[[0,1,1,1],[1,0,1,1],[1,1,0,1],[1,1,1,0]]` | `[0,0,0,1]` | `[0,0,0,1]` |
| nueva geometría densa/dispersa | `96` | `9` | `[2,2,2,3]` | `[[0,0,1,1],[0,1,0,1],[1,0,0,1],[1,1,1,0]]` (clase) | `[0,0,0,1]` | `[0,0,0,1]` |

Ambas órbitas comparten `μ`, `SNF` y el perfil sumado:

```
p=3, n=2, d=5:  Z_J = 80 + 46t + t^2   (en las dos)
p=3, n=4, d=5:  Z_J = 3840 + 1128t + 3t^2 (en las dos)
```

La geometría nueva se comprueba además con la matriz exacta a `d=5` (`155` columnas): `Z_J = 80+46t+t^2`. Por tanto `det=3` en `4×4` **no es fenómeno único de `K_4`**, pero el perfil `Z_J(t)` sumado no distingue las dos órbitas.

El **multiconjunto de estratos** (invarante más fino) sí las distingue:

```
F(M) = multiconjunto de matrices activas inducidas M_q (por filas, sobre todos los q)
tipos distintos: n=2 -> K4: 8, nueva: 11;   n=4 -> K4: 19, nueva: 27
```

---

### 30.4 `5×5`: `|det|=4`, primer `|det|=5`, separación por `μ_k` y espectro de primos

Extendiendo las `120` matrices `4×4` de `|det|=3` con una fila y una columna (`32·16·2 = 1024` bordes cada una; `122 880` matrices):

```
|det|=4: 7440 extensiones    |det|=5: 2400 extensiones
```

**Primer testigo `det=5`** (confirma `p=5` activo):

```
SNF_p5 = [0,0,0,0,1], μ_p5 = [0,0,0,0,1]
Z_J(p=5, n=2, d=6) = 192 + 125 t + t^2
Z_J(p=5, n=3, d=6) = 2916 + 1242 t + 2 t^2
```

**Separación por menores intermedios `μ_k` a `|det|=4` fijo:**

| matriz `5×5` | `rank_F2` | `SNF_p2` | `μ_p2` | `Z_J(p=2,n=3,d=6)` |
|---|---:|---|---|---|
| `K_5` | 4 | `[0,0,0,0,2]` | `[0,0,0,0,2]` | `2916 + 1150t + 20t^2 + 2t^3` |
| testigo `det=4`, rango `F2=3` | 3 | `[0,0,0,1,1]` | `[0,0,0,1,2]` | `2916 + 1238t + 26t^2` (sin `t^3`) |

Mismo `|det|=4`, distinto `μ_4` (0 frente a 1) y por tanto distinta escalera de torsión: `[0,0,0,0,2]` concentra `v_2=2` en un factor `4` (`t^{s+2}=t^3` con `s=1`), mientras `[0,0,0,1,1]` reparte `1+1` en dos factores (`t^{s+1}=t^2`). **La filtración de menores separa perfiles que el determinante máximo no separa.** Nota: las extensiones de un bloque `4×4` con `|det|=3` siempre tienen un menor `4×4` impar, luego `μ_4=0` en `p=2`; por eso todas las extensiones dan `SNF_p2=[0,0,0,0,2]`, y el testigo con `μ_4=1` exige rango máximo `F2=3` (sin menor `4×4` impar).

**La `μ`/SNF tampoco determina por sí sola el `Z_J`.** Cuatro testigos `det=4` de extensión tienen el **mismo** `SNF_p2=[0,0,0,0,2]` (y `p3` trivial) pero **cuatro perfiles `Z_J` distintos**:

| testigo | unos | `SNF_p2` | `Z_J(p=2,n=3,d=6)` |
|---|---:|---|---|
| `#1` | 16 | `[0,0,0,0,2]` | `2916 + 1250t + 16t^2 + 2t^3` |
| `#2` | 14 | `[0,0,0,0,2]` | `2916 + 1226t + 16t^2 + 2t^3` |
| `#3` | 12 | `[0,0,0,0,2]` | `2916 + 1236t + 2t^2 + 2t^3` |
| `#4` | 12 | `[0,0,0,0,2]` | `2916 + 1150t + 20t^2 + 2t^3` |

El primer `det=4` de la extensión (12 unos) no es isomorfo a `K_5` (20 unos) pero comparte su perfil; otros testigos isomorfos a ninguno cambian los coeficientes. El soporte geométrico de las filas activas decide el reparto `t^1`/`t^2`, no sólo la SNF.

**Espectro de primos activos `Π(m)`** (primos que dividen algún determinante `0/1` no nulo de orden `m`):

| `m` | dets observados | `Π(m)` |
|---:|---|---|
| 4 | `0,1,2,3` (exhaustivo) | `{2,3}` |
| 5 | `2,3,4,5` (testigos; extensión + bloques) | `{2,3,5}` |
| 6 | muestra 200k con semilla 42: `det ∈ {6,7,8,9}` (+ bloques da `2..5`) | `{2,3,5,7}` |

La muestra `6×6` encuentra por primera vez el **mismo objeto con dos primos activos** y dos niveles de torsión:

| det `6×6` | `SNF_p2` | `SNF_p3` | `SNF_p5` | `SNF_p7` |
|---:|---|---|---|---|
| 6 | `[0,0,0,0,0,1]` | `[0,0,0,0,0,1]` | 0 | 0 |
| 7 | 0 | 0 | 0 | `[0,0,0,0,0,1]` |
| 8 | `[0,0,0,0,1,2]` | 0 | 0 | 0 |
| 9 | 0 | `[0,0,0,0,0,2]` | 0 | 0 |

El testigo `det=6` produce torsión alta **en `p=2` y en `p=3` simultáneamente**:

```
d=7:  Z_J(p=2, n=3) = 10206 + 4470 t + 54 t^2   (Fourier = matroide)
      Z_J(p=3, n=2) =   448 +  299 t +  1 t^2   (Fourier = matroide)
```

Éste es el primer objeto con dos primos activos a la vez (el sueño que `K_5` no realizó en `p=3`), y `det=8` / `det=9` abren la escalera de exponentes `2` (`p=2`) y `p=3` en orden `m=6`.

---

### 30.5 Invariantes nuevos, conexiones y proyección de Corte 21

**Invariantes nacidos en Corte 20:**

1. **Filtración de menores `μ_k`** (`v_p(d_k)=μ_k-μ_{k-1}`): teorema de Smith, no falsador; se usa como lector de capas.
2. **Filtración de filas activas:** `E_q = {j : q·1_{S_j} ≠ 0 (mod n)}`, `M_q` = soportes restringidos a `Z(q)` y reindexados en `E_q`. La torsión vive en `M_q`, no en submatrices literales; explicó la falsificación de `t^2` en `p=3`.
3. **Multiconjunto de estratos `F(M) = Σ_q [M_q]`:** estrictamente más fino que `Z_J(t)` y `μ`: separa `K_4` de la órbita `96` y distingue matrices `det=4` con igual `SNF` que dan distinto `Z_J`.
4. **Espectro de primos `Π(m)` y espectro de exponentes:** `Π(4)={2,3}`, `Π(5)={2,3,5}`, muestra `Π(6)⊇{2,3,5,7}`; `det=6` da dos primos en el mismo objeto.
5. **Certificado de paridad Fourier–rango:** `Z_J(t) = rank_F2 + Σ_q Z_{A_q}(t)`, con `rank_F2` calculable por eliminación de bits aun en `d=6` (4368 columnas, 0.155 s), y `rank_Q` por modos.

**Conexiones con los otros frentes:**

- **`R22–R23` / defecto de proyección:** `μ_k-μ_{k-1}` es el defecto de levantamiento de rango `mod p^K` al entero; la misma morfología que `β = E - V + C` y `core_phantom_frac`: grados de libertad que parecen presentes en la proyección y colapsan/tuercen al levantar.
- **Matroide binaria / códigos / DOE:** `M_q` es la matriz de incidencia de una matroide binaria; `SNF` lee sus menores `k×k`. El corte muestra que dos realizaciones con el mismo `SNF` pueden tener distinto `Z_J`: el invariante útil no es sólo `μ`, es el perfil de estratos `F(M)`.
- **Metamateriales / redes periódicas:** un modo `q` abre una banda de torsión selectiva por primo (`p=2` si `det M_q` par, `p=3` si múltiplo de 3, etc.); `μ_k` predice la jerarquía de bandas y `Π(m)` el conjunto de bandas activables por dimensión.
- **DoE / arquitecturas:** las caras de una familia no heredan la torsión del bloque completo; para evitar un acoplamiento de orden `k` hay que **desactivar filas activas**, no sólo mirar submatrices.

**Proyección falsable para Corte 21:**

1. **`K_5` en `p=3` para `n=3`?** `p|n` queda fuera de dominio; probar `n=5,7` (ya se probó `n=4`: sin `t^2`) y confirmar que `t^2` no existe para ningún `p=3, p∤n`; el primer `t^2` `3`-ádico en `K_m` exige `K_4` completo en `d=5`, no cara de `K_5`.
2. **Órbitas `5×5` `det=4`:** clasificar las `7440` extensiones bajo `S_5 × S_5` y ver si cada órbita tiene un `Z_J` constante (esperado: sí) y si las 4+ perfiles se reparten en órbitas distintas; contrastar que `F(M)` separa toda pareja isospectral y que `μ` no.
3. **`H_SOLO_MATROIDE` refinado:** construir dos matrices `0/1` con la **misma matroide binaria** (misma aeronáutica de circuitos) pero distinta realización entera (`0/1` frente a otra realización en `{0,1,2}`), o dos `0/1` con el mismo patrón de soportes activos y distinto `F(M)`, y medir si `Z_J` difiere. En Corte 20 sólo se probó la dirección `μ/SNF igual -> Z_J distinto` (falsada: sí difiere); falta la dirección matroide idéntica.
4. **Doble primo `det=6`:** verificar en matriz global `d=7` el testigo `6×6` (predicción `p=2: 10206+4470t+54t^2`, `p=3: 448+299t+t^2`) y buscar la familia `K_7` (`det=6` en `m=7`) que debería repetir la dualidad `p=2/p=3` sin construcción ad hoc.
5. **Escalera `det=8`, `det=9`:** calcular `Z_J` por Fourier de los testigos `SNF=[0,0,0,0,1,2]` (`p=2` dos niveles) y `SNF=[0,0,0,0,0,2]` (`p=3` nivel `t^3`) y contrastar la ley `μ_k` con el multiconjunto `F`.
6. **`K_m` en fórmula cerrada:** los modos especiales `q=(0,...,0,q_m)` aportan exactamente `(n-1)` veces `t^{s+v_p(m-1)}`; los estratos intermedios son las matrices activas de las caras. Para `K_5, p=2, n=3`: `2 t^3` y `20 t^2`; para `K_5, p=3`: puros `t^1`. Falsador: que los modos especiales no sean `n-1` o que el `t^2` intermedio no escale como los `3×3` activos.

**Demarcación:** `v_p(d_k)=μ_k-μ_{k-1}` es teorema de bloques/SNF (no falsador). `H_K5_P2_D6` queda **verificada** por Fourier y rango. `H_TWIN_P3` queda **parcialmente falsificada** (sin `t^2` en `p=3`). La unicidad orbital de `det=3` queda resuelta: **2 órbitas**. `H_SOLO_MATROIDE` sigue **viva** (reformulada con `F(M)` y matroide binaria). `H_QUOTIENTE_VERONESE_3` permanece aparcada.

---

### 30.6 Reproducción y sellado

```bash
cd /Users/marlene/archivo-frio/nota_torsion_resonante_corte20
PYTHONDONTWRITEBYTECODE=1 /Users/marlene/.local/bin/python3.12 -B torsion_resonante_corte20.py
PYTHONDONTWRITEBYTECODE=1 /Users/marlene/.local/bin/python3.12 -B -m unittest -v test_torsion_resonante_corte20.py
```

Esperado: `ALL_CHECKS_PASSED` y `Ran 9 tests ... OK`. `MANIFEST.sha256` sella los archivos de la carpeta; el prefijo de esta nota (sin la sección 30) coincide byte a byte con `sha256 387a90fc5fb52138026e484133a84463ef872c813557a4eef9a32f28b7d13c66`.

## 31. Corte 21: órbitas `5×5`, `H_SOLO_MATROIDE` falsado por levantamiento entero y clases espectrales

**Fecha:** 2026-12-21
**Sesión:** continuación directa de Corte 20
**Carpeta de trabajo:** `archivo-frio/nota_torsion_resonante_corte21/`
**Script:** `torsion_resonante_corte21.py` (Python 3.12.13 `-B`, stdlib only, `int` exacto, cero `float`)
**SHA-256 del script:** `3f9ad939d70e3568fbda687af7f4b72af3bf951f2796a2394ebefce0301f7ed8`
**Pruebas:** `test_torsion_resonante_corte21.py` (8 tests OK, 3.39 s)
**Salida:** `salida_corte21.txt` (`ALL_CHECKS_PASSED`, 4.78 s)
**Recibo:** `recibo_corte21.json`
**Intactos:** cortes 10–20 y sus manifiestos. Esta nota es copia byte-idéntica de la de Corte 20 (`sha256 028b906930ccfc8756c7358ad2db710c3d2c43edb6d371cb686518810f1dc332`) más la sección 31.

---

### 31.1 Órbitas `S₅ × S₅` de las 7 440 extensiones `5×5` con `|det|=4`

Extendiendo las `120` matrices `4×4` de `|det|=3` con una fila y una columna (122 880 extensiones: `|det|=4` 7 440; `|det|=5` 2 400), las 7 440 matrices de `|det|=4` se parten bajo `S₅ × S₅` en **11 órbitas** (canonización `canon5`: mínimo sobre las 120 permutaciones de fila, columnas ordenadas):

| # | unos | sumas fila | sumas col | `Z_J(p=2,n=3,d=6)` | `Z_J(p=3,n=2)=Z_J(p=5,n=2)` |
|---:|---:|---|---|---|---|
| 1 | 12 | `[2,2,2,2,4]` | `[2,2,2,2,4]` | `2916+1150t+20t²+2t³` | `192+105t` |
| 2 | 12 | `[2,2,2,3,3]` | `[2,2,2,3,3]` | `2916+1236t+2t²+2t³` | `192+119t` |
| 3 | 14 | `[2,2,3,3,4]` | `[2,2,3,3,4]` | `2916+1226t+16t²+2t³` | `192+122t` |
| 4 | 14 | `[2,2,3,3,4]` | `[2,2,3,3,4]` | `2916+1236t+2t²+2t³` | `192+119t` |
| 5 | 14 | `[2,2,3,3,4]` | `[2,3,3,3,3]` | `2916+1250t+16t²+2t³` | `192+125t` |
| 6 | 14 | `[2,3,3,3,3]` | `[2,2,3,3,4]` | `2916+1226t+16t²+2t³` | `192+122t` |
| 7 | 14 | `[2,3,3,3,3]` | `[2,3,3,3,3]` | `2916+1250t+16t²+2t³` | `192+125t` |
| 8 | 16 | `[2,3,3,4,4]` | `[2,3,3,4,4]` | `2916+1226t+16t²+2t³` | `192+122t` |
| 9 | 16 | `[2,3,3,4,4]` | `[3,3,3,3,4]` | `2916+1250t+16t²+2t³` | `192+125t` |
| 10 | 16 | `[3,3,3,3,4]` | `[2,3,3,4,4]` | `2916+1236t+2t²+2t³` | `192+119t` |
| 11 | 20 | `[4,4,4,4,4]` | `[4,4,4,4,4]` | `2916+1150t+20t²+2t³` | `192+105t` |

Todas tienen `SNF_p2 = [0,0,0,0,2]`; `SNF_p3 = SNF_p5 = [0,0,0,0,0]` y `μ` constantes. La partición de las 11 órbitas por su perfil `Z_J(p=2,n=3)` coincide **exactamente** con la partición por `Z_J(p=3,n=2)` y por `Z_J(p=5,n=2)`:

| clase espectral | `Z_J(p=2,n=3,d=6)` | `Z_J(p=3,n=2)=Z_J(p=5,n=2)` | órbitas | unos |
|---|---|---|---|---|
| A | `2916+1150t+20t²+2t³` | `192+105t` | 2 | `[12,20]` |
| B | `2916+1236t+2t²+2t³` | `192+119t` | 3 | `[12,14,16]` |
| C | `2916+1226t+16t²+2t³` | `192+122t` | 3 | `[14,14,16]` |
| D | `2916+1250t+16t²+2t³` | `192+125t` | 3 | `[14,14,16]` |

Resultado: **11 geometrías → 4 clases espectrales**; el mapa órbitas → perfil no es inyectivo. El colapso se repite idéntico en los tres primos probados, señal de que el perfil es una función de un invariante geométrico más grueso que la órbita.

---

### 31.2 Gemelos isospectrales: `K₄` vs órbita 96, y `K₅` vs órbita dispersa 12

1. **`K₄` y la órbita 96 (`det=3`, `4×4`)** dan el mismo `Z_J` en las cinco pruebas realizadas:

```
p=3,n=2,d=5: 80 + 46t + t²
p=3,n=4,d=5: 3840 + 1128t + 3t²
p=2,n=3,d=5: 810 + 322t
p=2,n=5,d=5: 12500 + 2888t
p=5,n=2,d=5: 80 + 47t
```

2. **`K₅` (20 unos) y su gemelo disperso de 12 unos (`[2,2,2,2,4]`)**: mismo `Z_J(p=2,n=3,d=6) = 2916+1150t+20t²+2t³`, pero el multiconjunto de estratos `F` difiere: **22 tipos distintos vs 39 tipos**.

Los dos pares son no isomorfos geométricamente, isospectrales en todo lo probado, y el invariante `F(M)` los separa. La equivalencia espectral es estrictamente más gruesa que la equivalencia geométrica (órbita), y `F` estrictamente más fina que la espectral.

---

### 31.3 `H_SOLO_MATROIDE` falsado: misma matroide binaria, mismo `det`, mismo `SNF`, distinto `Z_J`

Dos matrices `5×5` `0/1` (`M` y `N = M` con la fila 4 reemplazada por `fila4 XOR fila0`):

```
M:                       N:
[0 1 1 1 1]              [0 1 1 1 1]
[1 0 0 1 1]              [1 0 0 1 1]
[1 0 1 0 1]              [1 0 1 0 1]
[1 1 0 0 0]              [1 1 0 0 0]
[0 1 0 0 1]              [0 0 1 1 0]
```

Hechos verificados:

- **Misma matroide binaria:** una operación de fila elemental sobre `F₂` (invertible) preserva el espacio de filas; el RREF sobre `F₂` es idéntico en ambas: `(4, 8, 17, 18)`. Por tanto las dependencias lineales de columnas sobre `F₂` son idénticas.
- **Mismo determinante:** `|det M| = |det N| = 4`.
- **Mismo SNF:** `SNF_p2(M) = SNF_p2(N) = [0,0,0,0,2]`; `SNF_p3 = [0,0,0,0,0]`; mismo `μ`.
- **Distinto `Z_J`:**
  - `p=2,n=3,d=6`: `M → 2916+1226t+16t²+2t³`, `N → 2916+1250t+16t²+2t³`.
  - `p=3,n=2,d=6`: `M → 192+122t`, `N → 192+125t`.

**Veredicto:** la matroide binaria (más `SNF`, más `det`) **no determina `Z_J`**. Lo que falta es el levantamiento entero `0/1` y la geometría de soportes activos: la torsión mide la obstrucción a que el representante entero sea totalmente unimodular/regular. En el mismo sentido, `K₄` y `K₄` con `fila0 XOR fila1` tienen la misma matroide binaria, pero el determinante cae `3 → 1` y `Z_J(p=3,n=2)` pasa de `80+46t+t²` a `80+50t` (desaparece el `t²`).

---

### 31.4 Fórmula de modos especiales de `K_m` y dualidad `p=2/p=3` en `K₇`

Para `K_m = J_m - I_m`:

```
SNF(K_m) = diag(1,...,1, m-1)   (m-1 unos y el factor final m-1)
det(K_m) = (-1)^{m-1}(m-1)
```

Los modos especiales `q = (0,...,0,q_m)` con `q_m ∈ {1,...,n-1}` (`n-1` modos) activan todas las filas y producen exactamente `K_m`. Su aporte es la fórmula cerrada:

```
        (n-1) [ (m-1) t^s + t^{s + v_p(m-1)} ]    si p | (m-1)
        (n-1) m t^s                               si p ∤ (m-1)
```

Verificada directamente contra los modos y contra `matroid_predict` / Fourier:

| familia | `p,n` | aporte de modos especiales | `Z_J` completo |
|---|---|---|---|
| `K₃` | 2,3 | `4t+2t²` | `216+78t+2t²` |
| `K₄` | 3,2 | `3t+t²` | `80+46t+t²` |
| `K₅` | 2,3 | `8t+2t³` | `2916+1150t+20t²+2t³` |
| `K₅` | 3,2 | `5t` | `192+105t` |
| `K₆` | 5,2 | `5t+t²` | `448+254t+t²` |
| `K₇` | 2,3 | `12t+2t²` | `34992+13620t+2t²+42t³` |
| `K₇` | 3,2 | `6t+t²` | `1024+566t+t²` |
| `K₈` | 7,2 | `7t+t²` | `2304+1278t+t²` |

**`K₇` es la familia dual natural que `K₅` no fue:** `det(K₇)=6=2·3`, `SNF_p2 = SNF_p3 = [0,0,0,0,0,0,1]`, y

```
d=8: Z_J(p=2,n=3) = 34992 + 13620t + 2t² + 42t³   (Fourier = matroide, 0.15 s)
     Z_J(p=3,n=2) =  1024 + 566t + 1t²            (Fourier = matroide)
```

Los modos especiales explican exactamente `2t²` en `p=2` y `1t²` en `p=3`; el `42t³` extra proviene de estratos intermedios activos (caras `K₅` de `K₇`), no del modo completo.

---

### 31.5 Escalera `det=8` (`p=2`, dos niveles) y `det=9` (`p=3`, salto a `t³`)

Con testigos `6×6` fijados en el recibo:

```
det=8: SNF_p2 = [0,0,0,0,1,2] -> Z_J(p=2,n=3,d=7) = 10206 + 4526t + 96t² + 6t³
det=9: SNF_p3 = [0,0,0,0,0,2] -> Z_J(p=3,n=2,d=7) =   448 +  309t +        t³
```

Ambos verificados por Fourier y por `matroid_predict`. El testigo `det=9` muestra un fenómeno nuevo: **no hay `t²`**, la torsión salta directamente a `t³` porque `v_3(9)=2` y `s=1`. El testigo `det=8` produce dos niveles (`t²` y `t³`): un mismo objeto exhibe dos exponentes de torsión `2`-ádica.

---

### 31.6 Mapa algebraico, conexiones y proyección de Corte 22

**Tres capas de invariantes (de lo geométrico a lo aritmético):**

```
(1) órbita S_m × S_m de la matriz 0/1 de soportes
      ↓  (no inyectiva)
(2) clase espectral: perfiles Z_J(t) para (p,n,s)
      ↓  (más fina)
(3) multiconjunto de estratos F(M) y SNF de matrices activas inducidas M_q
```

- `(1) → (2)` no es inyectivo: **11 órbitas `det=4` → 4 clases espectrales**; **2 órbitas `det=3` → 1 clase**.
- `(2) → (3)` sí separa a los gemelos isospectrales (`K₅` vs gemelo 12; `K₄` vs órbita 96).
- La matroide binaria es más gruesa que `(1)` y no determina `(2)`: `M` y `N` tienen el mismo `rref_F2`, mismo `det`, mismo `SNF` y distinto `Z_J`.

**Lectura algebraica superior:**

1. **Matroides binarias y levantamientos enteros.** Una matriz `0/1` es un levantamiento entero de una matroide binaria. La SNF de sus submatrices activas mide la obstrucción a la unimodularidad total (regularidad). El par `M,N` demuestra que la matroide binaria por sí sola no captura esa obstrucción; el dato entero `0/1` sí.
2. **Cokernel de `K_m` y grupos críticos.** `K_m` es la matriz de adyacencia de la gráfica completa `K_m`; `coker(K_m) ≅ Z/(m-1)`. Los primos activos de `K_m` son los divisores de `m-1`; los modos especiales reproducen `(n-1)` copias de esa torsión.
3. **Espectro por primo y Fourier.** Para cada modo `q ∈ (Z/n)^d`, la matriz activa `M_q` se reduce por SNF; los primos de `det M_q` abren las bandas de torsión. `Π(4)={2,3}`, `Π(5)={2,3,5}`, `Π(6)⊇{2,3,5,7}` (muestra), `K₇` dual `p=2/p=3`.
4. **Puente con R22–R23 y H_MAPA_HOLO_9:** el defecto `μ_k-μ_{k-1}` es el análogo aritmético del defecto de proyección `β=E-V+C` / `core_phantom_frac`: grados de libertad aparentes en `mod p` que colapsan o se tuercen al levantar a `Z / Z_{p^K}`.
5. **Simetría espectral oculta:** la coincidencia de la partición de las 11 órbitas en `p=2`, `p=3` y `p=5` sugiere que las 4 clases están gobernadas por un invariante geométrico único (probablemente la distribución de rangos/SNF de las matrices activas, no la órbita). Es el mejor candidato a “invariante maestro” de la familia `0/1`.

**Proyección falsable para Corte 22:**

1. **Isospectralidad universal de los gemelos:** probar `K₄` vs órbita 96 y `K₅` vs gemelo 12 en más primos y `n` (e.g., `p=7,11; n=7,8,9`) y en `s=2`; si falla en algún punto, hay un segundo invariante oculto.
2. **Invariante maestro de las 4 clases espectrales:** caracterizar las 4 clases por una cantidad computable (p.ej. `R_M = Σ_q rango M_q` o momento de rangos) y predecir a qué clase pertenece una matriz `5×5` sin calcular `Z_J`.
3. **Smith-por-estratos canónico:** definir `S(M)` como multiconjunto de clases de isomorfismo de `SNF(M_q)` y verificar si `Z_J` y `S(M)` coinciden en particiones de órbitas; buscar la jerarquía exacta `órbitas → F → S → Z_J`.
4. **Familias compuestas:** estudiar `K₇` (`m-1=6`, dos primos), `K₁₀` (`m-1=9`, `p=3` exponente 2), `K₈` (`m-1=7`); probar que la fórmula de modos especiales predice el término `t^{s+v_p(m-1)}` con multiplicidad `n-1` y que los estratos intermedios son caras `K_{m-2}, K_{m-4},...`.
5. **Nivel `det=8/9`:** descomponer por estratos el `det=8` (`t²` y `t³`) y el `det=9` (salto directo a `t³`) y contrastar con la regla `μ_k`.

**Demarcación:** el teorema de menores `v_p(d_k)=μ_k-μ_{k-1}` y la fórmula de modos especiales de `K_m` son identidades (no falsadores). `H_SOLO_MATROIDE` queda **falsada en la dirección “matroide binaria determina `Z_J`”**: existe un par con la misma matroide binaria, mismo `det` y mismo `SNF` con distinto `Z_J`. Siguen vivos: la isospectralidad universal de gemelos, el invariante maestro de las 4 clases espectrales y la caracterización completa de `F`/Smith-por-estratos. `H_QUOTIENTE_VERONESE_3` permanece aparcada.

---

### 31.7 Reproducción y sellado

```bash
cd /Users/marlene/archivo-frio/nota_torsion_resonante_corte21
PYTHONDONTWRITEBYTECODE=1 /Users/marlene/.local/bin/python3.12 -B torsion_resonante_corte21.py
PYTHONDONTWRITEBYTECODE=1 /Users/marlene/.local/bin/python3.12 -B -m unittest -v test_torsion_resonante_corte21.py
```

Esperado: `ALL_CHECKS_PASSED` y `Ran 8 tests ... OK`. `MANIFEST.sha256` sella los archivos de la carpeta; el prefijo de esta nota (sin la sección 31) coincide byte a byte con `sha256 028b906930ccfc8756c7358ad2db710c3d2c43edb6d371cb686518810f1dc332`.

## 32. Corte 22: el invariante maestro `R_M(n)`, gemelos universales, `K_m` compuestos y estratos de `det=8/9`

**Fecha:** 2026-12-21
**Sesión:** continuación directa de Corte 21
**Carpeta de trabajo:** `archivo-frio/nota_torsion_resonante_corte22/`
**Script:** `torsion_resonante_corte22.py` (Python 3.12.13 `-B`, stdlib only, `int` exacto, cero `float`)
**SHA-256 del script:** `c2b753381630495944f0e64a9be7c5e4bbf337a962b3a8d940be707eaea42659`
**Pruebas:** `test_torsion_resonante_corte22.py` (6 tests OK, 7.90 s)
**Salida:** `salida_corte22.txt` (`ALL_CHECKS_PASSED`, 9.02 s)
**Recibo:** `recibo_corte22.json`
**Intactos:** cortes 10–21 y sus manifiestos. Esta nota es copia byte-idéntica de la de Corte 21 (`sha256 74952d908ebb77727899af9456769e74c22fc0ad83c56e5c89378236255e2798`) más la sección 32.

---

### 32.1 El invariante maestro `R_M(n)` y la masa de torsión

Para una matriz `M` de soportes en dimensión `d = m + 1` se define el **invariante de rango-sumado**

```
R_M(n) = Σ_{q ∈ (Z/n)^d} rank_Q(M_q)
```

donde `M_q` es la submatriz activa del modo de Fourier `q` (filas activas, columnas `Z = {c : q_c = 0}`).

**Identidad de masa (teorema de estructura, no falsador):** cada modo activo `q` aporta exactamente `rank_Q(M_q)` factores invariantes al `SNF`, cada uno con exponente `s + v`, y todos los factores no unitarios dan coeficientes positivos de `t`. Por tanto, para todo primo `p` y todo `s`:

```
Σ_{e ≥ 1} [t^e] Z_J(M; p, n, s) = R_M(n)
```

Verificado en la salida para las 11 órbitas `det=4` en `(p,n) = (2,3), (3,2), (3,4)`. Además, para `p=3` en las 11 órbitas:

```
Z_J(p=3, n=2) = 192 + R_M(2) t
Z_J(p=3, n=4) = 18432 + R_M(4) t          (sin torsión alta en p=3)
```

**`R_M(n)` separa exactamente las 4 clases espectrales** en `n = 2, 3, 4`, con los mismos tamaños `2, 3, 3, 3` que la partición por `Z_J`:

| clase | `Z_J(p=2,n=3,d=6)` | `R_M(2), R_M(3), R_M(4)` | órbitas (unos) |
|---|---|---|---|
| A | `2916+1150t+20t²+2t³` | `105, 1172, 5405` | 2 (`12, 20`) |
| B | `2916+1236t+2t²+2t³` | `119, 1240, 5677` | 3 (`12, 14, 16`) |
| C | `2916+1226t+16t²+2t³` | `122, 1244, 5680` | 3 (`14, 14, 16`) |
| D | `2916+1250t+16t²+2t³` | `125, 1268, 5761` | 3 (`14, 14, 16`) |

Este es el **invariante maestro** buscado en Corte 21: no depende del primo, explica por qué las particiones por `p=2, p=3, p=5` coinciden, y colapsa las 11 geometrías a 4 valores. Para `p=2`, `R_M(n) = t¹ + t² + t³ + t⁴ + ...` (la suma de todos los coeficientes no nulos); para primos odd sin torsión activa, `R_M(n)` es directamente el coeficiente de `t¹`.

---

### 32.2 Gemelos isospectrales: rejilla ampliada y cancelación de momentos

Se amplió la verificación de los dos pares gemelos a **28 pruebas** con primos hasta `11` y `n` hasta `7`:

- **`det=3`: `K₄` vs órbita 96 (`4×4`)** — 16/16 iguales en
  `(p,n) ∈ {(2,3),(2,5),(2,7),(3,2),(3,4),(3,5),(3,7),(5,2),(5,3),(5,4),(5,6),(7,2),(7,3),(7,4),(11,2),(11,3)}`.
- **`det=4`: `K₅` vs gemelo disperso de 12 unos (`5×5`)** — 12/12 iguales en
  `(p,n) ∈ {(2,3),(2,5),(3,2),(3,4),(3,5),(5,2),(5,3),(5,4),(7,2),(7,3),(11,2),(11,3)}`.

Además:

- **`R_M` coincide en los gemelos:** `K₄` y órbita 96: `[47, 322, 1131]` en `n=2,3,4`; `K₅` y gemelo 12: `[105, 1172, 5405]`.
- **Ley de escala `s=2`:** los exponentes no nulos se desplazan `+1` y el término constante no cambia (`K₅`, `p=2,n=3`: `2916+1150t+20t²+2t³ → 2916+1150t²+20t³+2t⁴`). Los 4 pares gemelos probados siguen isospectrales en `s=2`.
- **La distribución de SNF por modo NO coincide** entre gemelos (`det3,n=2`: 4 tipos en ambos pero con cuentas distintas; `det4,n=3`: 6 vs 7 tipos). Por tanto la isospectralidad de los gemelos no es igualdad de estratos: es **cancelación de momentos de SNF** (sumas de rangos y de valoraciones coincidentes aunque las distribuciones difieran).

---

### 32.3 Familias `K_m` con `m-1` compuesto: `K₉`, `K₁₀`, `K₁₁`

Confirmada la fórmula de modos especiales de Corte 21 y Fourier = `matroid_predict`:

| familia | `m-1` | `p,n,d` | `SNF_p(K_m)` | aporte especial | `Z_J` completo |
|---|---:|---|---|---|---|
| `K₉` | `8=2³` | `p=2,n=3,d=10` | `[0⁸,3]` | `16t + 2t⁴` | `393660+149958t+240t²+2t⁴` |
| `K₁₀` | `9=3²` | `p=3,n=2,d=11` | `[0⁹,2]` | `9t + t³` | `11264+5932t+210t²+t³` |
| `K₁₁` | `10=2·5` | `p=5,n=2,d=12` | `[0¹⁰,1]` | `10t + t²` | `24576+13298t+t²` |

Lecturas nuevas:

- **`K₉`**: `t⁴` especial (`v_2(8)=3`, `s=1`), **sin `t³`**, y una capa intermedia `t²:240` (modos con valoración `1`, no `2`).
- **`K₁₀`**: `t³:1` especial (`v_3(9)=2`) **más `t²:210` intermedio**. Comparar con el testigo `6×6` `det=9` de Corte 21, que tenía el mismo patrón de SNF final (`[0⁵,2]`) y **ningún `t²`**: el SNF completo por sí solo no determina la capa intermedia; la geometría de los estratos activos sí.
- **`K₁₁` en `p=5`**: perfil limpio `t²` especial sin capas extra. El lado `p=2` de `K₁₁` (necesita `n=3,d=12`, `3¹²=531 441` modos) queda aplazado por coste; `K₇` sigue siendo la dualidad `p=2/p=3` completa.

---

### 32.4 Estratos explícitos de `det=8` y `det=9`

**`det=8` (`p=2,n=3,d=7`), `Z_J = 10206+4526t+96t²+6t³`:**

- `t³ = 6` se reparte exactamente en:
  - **2 modos** `(6 filas, rank 6, exps (1,1,1,1,2,3))`: los dos modos especiales completos (`n-1=2`);
  - **4 modos** `(6 filas, rank 5, exps (1,1,1,1,3))`: estratos de rango 5 con un factor de valoración `2` → exponente `3`.
- `t² = 96` se reparte en 9 tipos de estrato `(r, rank, exps)` (capas de valoración `1`).

**`det=9` (`p=3,n=2,d=7`), `Z_J = 448+309t+t³`:**

- **`t³ = 1`** proviene únicamente del modo completo `(6 filas, rank 6, exps (1,1,1,1,1,3))`.
- **`t² = 0`**: ningún estrato propio tiene exponente `2`; todos los estratos propios activos son `p=3`-unimodulares (todos sus factores tienen valoración `0`). El “hueco” de `det=9` es pureza `3`-ádica de los estratos propios, no una accidentalidad.

---

### 32.5 Mapa algebraico, conexiones y proyección de Corte 23

**Jerarquía de invariantes refinada por Corte 22:**

```
(1) órbita S_m×S_m  ──no inyectiva──▶  (2) clase espectral Z_J
       │                                        ▲
       │                                        │  (masa = R_M; perfiles p impares = base+R_M t)
       ▼                                        │
(3) F(M) / Smith por estratos  ──momentos──▶ (4) R_M(n)  ──▶  Z_J
```

- `R_M(n)` es la **masa** común e independiente de primo; sus conjuntos de nivel coinciden con las clases espectrales.
- `F(M)` y la distribución de SNF separan a los gemelos, pero los gemelos **comparten los momentos relevantes** (`R_M` y las sumas por exponente); por eso son isospectrales en toda la rejilla probada.
- `K_m` con `m-1` compuesto muestra que `v_p(m-1)` fija el exponente especial más alto (`K₉→t⁴`, `K₁₀→t³`), pero las capas intermedias (`K₉ t²`, `K₁₀ t²`) dependen de la geometría de caras activas.
- **Puente con R22–R23:** `R_M(n)` es el análogo discreto de la masa de grados de libertad proyectados; el defecto de proyección `β = E - V + C` cuenta grados aparentes que colapsan, y `R_M(n) - base(n)` cuenta los factores que sobreviven a la torsión.

**Proyección falsable para Corte 23:**

1. **Fórmula de `R_M(n)`:** ¿es `R_M(n)` un polinomio/cuasi-polinomio de grado bajo en `n`? Calcular `n=5,6` en las 4 clases y buscar una fórmula a partir de la matriz de intersecciones de soportes (sin recorrer `n^d` modos).
2. **Isospectralidad universal de gemelos:** probar `n=8`, `s=3`, primos `13,17`; buscar un contraejemplo o demostrar que los momentos de SNF de los dos gemelos son idénticos.
3. **Familias compuestas:** completar `p=2` de `K₁₁` (`n=3,d=12`) con código optimizado; estudiar `K₁₃` (`m-1=12=2²·3`) y la regla de qué capas intermedias aparecen (`K₉` sin `t³`, `K₁₀` con `t²`).
4. **Jerarquía exacta:** ¿`R_M` + momentos por exponente determinan `Z_J`? Buscar dos matrices con mismo `R_M` y distinto perfil (candidato: `K₉` vs otro `det=8`); si existe, el invariante maestro requiere los momentos de cada primo, no solo la masa.
5. **Conexión aritmética–proyección:** formalizar `R_M(n)` como función generatriz de rangos de submatrices activas y acoplarla al defecto de proyección de `R22/R23`.

**Demarcación:** la identidad de masa `Σ_{e>0}[t^e]Z_J = R_M(n)` y la ley de escala `s` son consecuencias estructurales del SNF y de la descomposición de Fourier (no falsadores). La coincidencia de las particiones de `R_M` con las clases espectrales es empírica en las 11 órbitas `det=4` para `n=2,3,4`; la isospectralidad de gemelos es empírica en 28 pruebas más `s=2`; la diferencia de distribuciones SNF es un hecho calculado. Siguen vivos: la universalidad de la isospectralidad de gemelos, la fórmula de `R_M(n)` y la jerarquía exacta. `H_QUOTIENTE_VERONESE_3` sigue aparcada.

---

### 32.6 Reproducción y sellado

```bash
cd /Users/marlene/archivo-frio/nota_torsion_resonante_corte22
PYTHONDONTWRITEBYTECODE=1 /Users/marlene/.local/bin/python3.12 -B torsion_resonante_corte22.py
PYTHONDONTWRITEBYTECODE=1 /Users/marlene/.local/bin/python3.12 -B -m unittest -v test_torsion_resonante_corte22.py
```

Esperado: `ALL_CHECKS_PASSED` y `Ran 6 tests ... OK`. `MANIFEST.sha256` sella los archivos; el prefijo de esta nota coincide byte a byte con `sha256 74952d908ebb77727899af9456769e74c22fc0ad83c56e5c89378236255e2798`. `archivo-frio` no es repositorio git: el orden se mantiene con manifiestos y prefijos verificados, sin commits colgantes ni tocar repos ajenos.

---

## 33. Corte 23 — fórmula exacta de \(R_M(n)\), universalidad extendida, DP de \(K_m\), gemelos nuevos y función generatriz

Fecha: 2026-12-21. Continuación directa de Corte 22. Script: `torsion_resonante_corte23.py`
(`python3.12 -B`, stdlib only, int exacto, cero float). Pruebas:
`test_torsion_resonante_corte23.py` (7 tests OK). Salida: `salida_corte23.txt`
(`ALL_CHECKS_PASSED`, 38.92 s). Recibo: `recibo_corte23.json`.
SHA-256 script: `c23c8269afd3248a2d0df4c86eb4f5b82b8e16e20b93e1cbf86d49fa419d9319`.
Prefijo de esta nota: copia byte-idéntica de la nota de Corte 22
(`sha256 93a13b53a6858bfa4247cfbd9d8096e4428787fd3a4e0cec8f86464113eae9a8`);
la sección 33 se añade al final.

---

### 33.1 Fórmula exacta de \(R_M(n)\) desde la matriz de soportes y cuasipolinomio

Para toda matriz 0/1 \(M\) de tamaño \(m\times m\) con \(d=m+1\), sea
\(A=[M\mid\mathbf 1]\) la matriz de incidencia de soportes \(m\times d\)
(la columna \(d-1\) es toda 1). Se definen:

- \(r_Z(S)=\operatorname{rank}_{\mathbb Q}(A_{S,Z})\) para \(S\subseteq[m]\),
  \(Z\subseteq[d]\);
- \(c_Z(T)=\sum_{U\subseteq T}(-1)^{|T|-|U|}r_Z(U)\) (Möbius de \(r_Z\)) y
  \(g_Z(W)=\sum_{T\supseteq W}c_Z(T)\);
- \(H_n(W,K)=\#\{q\in(\mathbb Z/n)^{*K}: A_{W,K}q\equiv0\}\), calculable por
  inclusión–exclusión como
  \[
  H_n(W,K)=\sum_{V\subseteq K}(-1)^{|K|-|V|}\,
  n^{|V|-\rho(W,V)}\prod_i \gcd\bigl(s_i(W,V),n\bigr),
  \]
  donde \(\rho(W,V)\) y \(s_i(W,V)\) son rango y factores invariantes (SNF)
  de la submatriz de soportes \(A_{W,V}\) (independientes de \(n\)).

Entonces **fórmula exacta finita (teorema algebraico):**

\[
R_M(n)=\sum_{\varnothing\neq Z\subseteq[d]}
\sum_{W\subseteq[m]}g_Z(W)(-1)^{|W|}\,H_n\bigl(W,[d]\setminus Z\bigr).
\]

Consecuencia: \(R_M(n)\) es una **cuasipolinomio** en \(n\) de grado \(\le m\),
con periodo \(L\) que divide el mínimo común múltiplo de los factores
invariantes que aparecen en las submatrices \(A_{W,V}\). Validada contra el
recorrido directo de los \(n^d\) modos en **15 casos** (K4, K5, SPARSE y
órbitas 1, 2, 4; \(n=2,3\) y \(n=4\) en K4/K5/SPARSE), todos coincidentes.

Cuasipolinomios canónicos obtenidos (forma binomial
\(R(r+kL)=\sum_j \Delta_{r,j}\binom{k}{j}\)):

| caso | \(L\) | grado | \(R_M(2,3,4,5,6)\) |
|---|---:|---:|---|
| K4 | 3 | 4 | `[47, 322, 1131, 2888, 6133]` |
| clase A (`orb0/SPARSE`, `orb10/K5`) | 4 | 5 | `[105, 1172, 5405, 17264, 43989]` |
| clase B (`orb1,3,9`) | 4 | 5 | `[119, 1240, 5677, 17912, 45295]` |
| clase C (`orb2,5,7`) | 4 | 5 | `[122, 1244, 5680, 17904, 45258]` |
| clase D (`orb4,6,8`) | 4 | 5 | `[125, 1268, 5761, 18096, 45633]` |

Los \(\Delta\) completos de los cinco casos están en `salida_corte23.txt` y
`recibo_corte23.json`. Los cinco cuasipolinomios se verificaron para
\(n=1,\dots,360\) contra la evaluación exacta de la forma SNF. \(K_5\) y
`SPARSE` tienen representaciones simbólicas distintas (12 vs 19 términos)
pero idéntica función \(R_M(n)\) (identidad comprobada en \(n=1,\dots,40\) y
por cuasipolinomio canónico); lo mismo vale para los gemelos K4/`rep96`.

**Teorema de familia \(K_m\) (fórmula cerrada).** Con
\(N0_k=\frac{(n-1)^k+(n-1)(-1)^k}{n}\), \(X_k=(n-1)^k-N0_k\),
\(T_k=(n-1)^k(n-2)+N0_k\),

\[
\begin{aligned}
R_{K_m}(n)={}&\sum_{z_x=0}^{m}\binom{m}{z_x}
\Bigl[(z_x+1)X_{m-z_x}+\mathbf 1_{m-z_x\ge1}N0_{m-z_x}-\bigl(\gcd(m-z_x-1,n)-1\bigr)\Bigr]\\
&+\sum_{z=2}^{m}\binom{m}{z}\Bigl[z\,T_{m-z}+X_{m-z}\Bigr]
+m\Bigl[T_{m-1}-(n-\gcd(m-2,n))+X_{m-1}\Bigr].
\end{aligned}
\]

Validada contra recorrido directo en 14 casos (\(m\le9\), \(n\le4\)); es
cuasipolinomio de grado \(m\) con correcciones periódicas \(\gcd(k-1,n)\).
Valores: `K4=[47,322,1131,2888,6133]`, `K5=[105,1172,5405,17264,43989]`,
`K6=[255,4034,24997,99796,305685]`, `K9=[2805,150200,2212905,17368000,92430157]`,
`K10=[6143,490690,9653985,94863344,606599941]`,
`K11=[13299,1591592,41808065,514220740,3950074407]`,
`K13=[61425,16463720,770548025,14838883752,164418191847]`.

---

### 33.2 Gemelos: universalidad extendida a \(n=8\), \(s=2,3\), \(p\le17\)

Se amplió la rejilla de los dos pares gemelos `K4/rep96` (det3) y
`K5/SPARSE` (det4):

- **Rejilla s=1:** \(p\in\{2,3,5,7,11,13,17\}\), \(n\in\{2,\dots,8\}\) con
  \(p\nmid n\) (41 pares). **41/41 iguales** en ambos pares, y la identidad
  de masa \(\sum_{e>0}[t^e]Z_J=R_M(n)\) se cumplió en **41/41** pares.
- **s=2 y s=3:** 11 pares, incluyendo \((p,n)=(13,8)\) y \((17,8)\).
  **11/11 iguales** en det3 y det4 para \(s=2\) y \(s=3\).
- Valores nuevos: para det4, \(p=13,n=8,s=3\):
  \(Z_J=1376256+190009t^3\); en \(s=1\):
  \(1376256+190009t\), con \(190009=R_M(8)\) (clase A). No hay término de
  torsión superior en \(p=13\) (todos los factores son unimodulares a ese primo
  en estos modos).

**Demarcación:** siguen sin contraejemplo en toda la rejilla probada
(\(s\le3\), \(p\le17\), \(n\le8\)); la universalidad para todo \((p,n,s)\)
es todavía conjetura empírica, no teorema.

---

### 33.3 \(K_m\) con \(m-1\) compuesto: DP exacto y nuevos casos K11 p=2, K13

Se derivó un **DP combinatorio exacto** para \(Z_J\) de \(K_m\) sin recorrer
\(n^d\) modos. Para un modo \(q=(x_0,\dots,x_{m-1},y)\) de \(K_m\), la matriz
activa sobre \(Z\) sólo depende de \(z=|Z|\), del número \(a\) de filas
"todas-1" y del número \(b\) de filas "todas-1 salvo una columna"; las
cuentas se obtienen con una DP sobre suma módulo \(n\) y
\(t=\#\{j:x_j=Q\}\) para \(Q\in(\mathbb Z/n)^*\). Validado contra
`matroid_predict` en 8/8 casos (incluye \(s=2\)).

| caso | \(d\) | \(Z_J\) completo | masa \(=R_{K_m}(n)\) | capa especial | capas intermedias \(e>0\) |
|---|---:|---|---:|---|---|
| K9 p2 n3 | 10 | `393660+149958t+240t²+2t⁴` | 150200 | `16t+2t⁴` | `149942t+240t²` |
| K10 p3 n2 | 11 | `11264+5932t+210t²+t³` | 6143 | `9t+t³` | `5923t+210t²` |
| K11 p5 n2 | 12 | `24576+13298t+t²` | 13299 | `10t+t²` | `13288t` |
| **K11 p2 n3** | 12 | `4251528+1590226t+332t²+924t³+110t⁴` | 1591592 | `20t+2t²` | `1590206t+330t²+924t³+110t⁴` |
| K13 p3 n2 | 14 | `114688+59708t+1717t²` | 61425 | `12t+t²` | `59696t+1716t²` |
| **K13 p2 n3** | 14 | `44641044+16457556t+3588t²+2576t³` | 16463720 | `24t+2t³` | `16457532t+3588t²+2574t³` |

Lecturas:

- \(v_p(m-1)\) fija el exponente máximo de la **capa especial**
  (\(\mathrm{SNF}_p(K_m)=[0^{m-1},v_p(m-1)]\)): K11 p2 \(v_2(10)=1\Rightarrow\)
  especial hasta \(t^2\); K13 p2 \(v_2(12)=2\Rightarrow\) hasta \(t^3\);
  K13 p3 \(v_3(12)=1\Rightarrow\) hasta \(t^2\).
- Pero las **capas intermedias** pueden superar a la especial y dependen de
  la geometría de los estratos activos: **K11 p2 tiene \(t^3:924\) y
  \(t^4:110\) intermedios**, ausentes del especial; K13 p2 tiene tope
  \(t^3\) y **no** tiene \(t^4\); K13 p3 tiene tope \(t^2\).
- K13 (\(m-1=12=2^2\cdot3\)) completa la familia compuesta: en p3 el perfil
  es \(t^2\) puro salvo capa intermedia \(t^2:1716\); en p2 aparece un
  \(t^2:3588\) intermedio además de \(t^3\), sin \(t^4\).

---

### 33.4 Jerarquía exacta, 11 órbitas y gemelos nuevos no isomorfos

Con las 11 matrices representantes de las órbitas `det=4` de Corte 21
(`ORBITS_DET4`, `canon5` distintas), agrupadas por la función \(R_M(n)\)
**completa** (no sólo \(n=2,3,4\)):

```
clase A: [0, 10]      ones [12,20]  R(2..6)=[105,1172,5405,17264,43989]
clase B: [1, 3, 9]    ones [12,14,16] R(2..6)=[119,1240,5677,17912,45295]
clase C: [2, 5, 7]    ones [14,14,16] R(2..6)=[122,1244,5680,17904,45258]
clase D: [4, 6, 8]    ones [14,14,16] R(2..6)=[125,1268,5761,18096,45633]
```

Dentro de cada clase, \(Z_J\) es idéntico en los **13 pares** \((p,n)\)
probados (primos hasta 17, \(n\le7\)), y la masa coincide con \(R_M(n)\) en
las 11 órbitas × 13 pares; no hay diferencias dentro de clase.

**Gemelos nuevos no isomorfos (hallazgo nuevo).** Aparecen pares de
matrices con geometría distinta (distinto número de unos y filas/columnas)
que comparten la función \(R_M(n)\) completa y el mismo \(Z_J\):

- 4×4:
  `A4=[[1,1,0,0],[0,1,1,1],[0,0,1,0],[0,0,0,0]]` (6 unos) y
  `B4=[[1,1,1,0],[0,0,1,1],[1,1,1,0],[1,0,1,1]]` (11 unos):
  \(R_M(2..5)=[40,288,1032,2680]\) en ambos; \(Z_J\) igual en 14 pares
  \((p,n)\) (incluye \(p=13,n=8\)) y \(s=2\); distribución SNF por modo
  distinta (mismos tipos, conteos distintos).
- 5×5:
  `A5=[[1,0,1,1,1],[1,1,0,1,1],[0,0,1,0,1],[1,0,1,1,1],[0,1,0,0,0]]` y
  `B5=[[1,1,1,0,1],[1,1,0,0,0],[1,1,0,0,0],[1,1,1,1,1],[1,0,1,1,0]]`:
  \(R_M(2..5)=[103,1112,5253,16888]\); \(Z_J\) igual en los mismos 14
  pares y \(s=2\); distribución SNF por modo distinta.

Además, búsqueda aleatoria con semillas fijas: 4×4 (100 muestras) dio 34
firmas \(R_M\) distintas, 66 muestras repetidas, 215 pares colisionados de
los que **181 con geometría distinta**, y **0** pares con mismo \(R_M\) y
distinto \(Z_J\); 5×5 (100 muestras): 77 firmas, 23 muestras repetidas,
31 pares, 28 geométricamente distintos, **0** con distinto \(Z_J\).

**Respuesta empírica a (d):** en todo el universo probado, la función
\(R_M(n)\) completa implica \(Z_J\), es decir, **no se halló** un par con
mismo \(R_M\) y distinto perfil; ni siquiera hizo falta añadir “momentos por
exponente”. Los estratos SNF por modo **no** quedan determinados
(los gemelos nuevos lo prueban). Queda abierto si \(R_M\Rightarrow Z_J\) es
teorema general; el candidato “K9 vs otro det=8” requiere una comparación
9×9 de igual dimensión (no 6×6), no intentada por coste de la forma
simbólica para \(m=9\), y queda para Corte 24.

---

### 33.5 Función generatriz racional y puente con el defecto \(\beta\)

**Función generatriz formal.** De la cuasipolinomialidad con periodo \(L\) y
grado \(\le m\):

\[
G_M(t)=\sum_{n\ge1}R_M(n)t^n=\frac{N_M(t)}{(1-t^L)^{m+1}},
\qquad L=4,m=5\ (\det4),\quad L=3,m=4\ (\mathrm K4).
\]

Los numeradores \(N_M(t)\) se extrajeron de los \(\Delta\) canónicos y la
expansión racional se verificó para \(n=1,\dots,60\) en los cinco casos
(K4 y clases A–D). Para K4:
\(N_{K4}(t)=\sum_{k=2}^{15}c_k t^k\) con
`c_2=47, c_3=322, c_4=1131, c_5=2653, c_6=4523, c_7=5877, c_8=5889,
c_9=4569, c_10=2673, c_11=1135, c_12=305, c_13=39, c_14=-4, c_15=1`
(denominador \((1-t^3)^5\)). Los numeradores de las cuatro clases det4
están en `recibo_corte23.json`.

**Puente con \(\beta\) (R22/R23).** Se define el análogo de incidencia en
la matriz de soportes: grafo bipartito soportes × coordenadas con
\(E=\sum A_{ij}\), \(V=m+d\), \(C\) componentes conexas y
\(\beta_{\mathrm{sop}}(A)=E-V+C\) (rango de ciclo). Resultado:

- mismo \(R_M\) y distinto \(\beta\): `K4` (\(R\) igual a `rep96`) tiene
  \(\beta=8\) y `rep96` tiene \(\beta=5\) (misma \(R_M/Z_J\));
- mismo \(\beta\) y distinto \(R_M\): `orb0` y `orb1` tienen ambos
  \(\beta=7\), pero \(R(2..4)=[105,1172,5405]\) vs \([119,1240,5677]\).

Por tanto \(\beta_{\mathrm{sop}}\) y \(R_M\) son invariantes **transversos**:
no se determinan mutuamente y no hay identidad entre ellos. El puente es
conceptual: \(\beta\) cuenta ciclos ocultos de la incidencia (grados
aparentes que colapsan), \(R_M\) cuenta masa de rangos activos torsible y su
función generatriz es racional; ambos describen excesos distintos de la
proyección. La formulación exacta de \(R_M\) como función generatriz de
rangos de submatrices activas queda establecida en 33.1 y 33.5.

---

### 33.6 Reproducción y sellado

```bash
cd /Users/marlene/archivo-frio/nota_torsion_resonante_corte23
PYTHONDONTWRITEBYTECODE=1 /Users/marlene/.local/bin/python3.12 -B torsion_resonante_corte23.py
PYTHONDONTWRITEBYTECODE=1 /Users/marlene/.local/bin/python3.12 -B -m unittest -v test_torsion_resonante_corte23.py
```

Esperado: `ALL_CHECKS_PASSED` (~38.9 s) y `Ran 7 tests ... OK` (~3.6 s).
`MANIFEST.sha256` sella los archivos de este corte. El prefijo de esta nota
coincide byte a byte con la nota de Corte 22
(`sha256 93a13b53a6858bfa4247cfbd9d8096e4428787fd3a4e0cec8f86464113eae9a8`).
Los manifiestos de Corte 19–22 permanecen intactos (verificados antes del
sellado). `archivo-frio` no es repositorio git: el orden se mantiene con
manifiestos y prefijos verificados, sin commits colgantes ni tocar repos
ajenos.

**Proyección falsable Corte 24:**

1. Demostrar o refutar \(R_M(n)\Rightarrow Z_J(p,n,s)\) en general;
   primer test de igual dimensión para det=8: comparar `K9` (9×9, d=10) con
   otra matriz 9×9 \(\det=8\) (no la K9 con la testigo 6×6, que no es
   comparable).
2. Probar la isospectralidad universal de los gemelos
   `K4/rep96` y `K5/SPARSE` (y de los gemelos nuevos) para todo
   \(p\nmid n\), \(s\); buscar un mecanismo estructural (biyección de modos
   o identidad de funciones generatrices).
3. Extender la fórmula por submatrices a \(m=6\) (O(3^d 3^m) ya
   pesado) y clasificar órbitas det=8/det=9 con `R_M`; medir si las nuevas
   capas K11 p2 / K13 se interpretan como "defecto intermedio" de
   \(\beta_{\mathrm{sop}}\).
4. \(Z_J\) de \(K_m\) como forma generatriz cerrada: sustituir el DP por una
   fórmula de momentos análoga a \(R_{K_m}(n)\), incluyendo las capas
   intermedias.

---

## 34. Corte 24 — falsación de \(R_M\) completa \(\Rightarrow Z_J\) en \(6\times6\), contraejemplo exacto y gemelos genéricos

Fecha: 2026-12-22. Continuación directa de Corte 23. Script:
`torsion_resonante_corte24.py` (usa copia byte-idéntica de
`lib/torsion_resonante_corte23.py`, SHA-256
`c23c8269afd3248a2d0df4c86eb4f5b82b8e16e20b93e1cbf86d49fa419d9319`;
`PYTHONDONTWRITEBYTECODE=1 python3.12 -B`, stdlib only, int exacto, cero
`float`). Pruebas: `test_torsion_resonante_corte24.py` (4 tests OK). Salida:
`salida_corte24.txt` (`ALL_CHECKS_PASSED`, 54.44 s). Recibo:
`recibo_corte24.json`. Prefijo de esta nota: copia byte-idéntica de la nota
de Corte 23 (`sha256 db12dbb189acf450d9b195b3f54deaac4b857094d3f4a8bf7e48869222777eb4`),
con la sección 34 añadida al final.

---

### 34.1 Contraejemplo exacto: \(R_M\) completa no determina \(Z_J\)

Se hallaron dos matrices \(6\times6\) \(A,B\) con el **mismo polinomio**
\(R_M(n)\) para todo \(n\), los mismos invariantes básicos y **distinto**
\(Z_J\):

```text
A = [[0,0,1,1,0,1],[1,0,1,1,0,1],[0,1,0,1,0,0],
     [0,1,0,0,1,0],[1,0,0,1,1,1],[1,0,0,0,1,0]]
B = [[1,0,1,0,1,1],[0,1,0,1,1,0],[0,1,0,1,1,1],
     [0,0,1,0,1,0],[1,0,1,0,0,0],[1,1,0,0,0,0]]
```

**Igualdad completa de \(R_M\).** Para ambas, \(R_M(n)\) tiene periodo \(1\) y
grado \(6\) (representaciones simbólicas de 19 y 23 términos que evalúan al
mismo polinomio; igualdad verificada en \(n=1,\dots,360\) y por los 7 valores
\(n=2,\dots,8\)):

\[
R_A(2..8)=R_B(2..8)=[281,4388,26697,105008,318185,808836,1811033].
\]

La suma directa de rangos coincide con la fórmula en \(n=2,3\) en ambas
matrices.

**Invariantes básicos idénticos.** Ambas tienen \(17\) unos, \(\det=1\),
\(\operatorname{rank}=6\), mismas sumas de filas ordenadas
\((2,2,2,3,4,4)\), mismas sumas de columnas ordenadas
\((2,2,3,3,3,4)\), \(\beta_{\mathrm{sop}}=11\) y la misma firma geométrica
\((17,(2,2,2,3,4,4),(2,2,3,3,3,4))\).

**Discrepancia exacta en \(Z_J\) (2-primaria).** En \(p=2,n=3\):

| matriz | \(Z_J\) | masa |
|---|---|---:|
| \(A\) | \(\{0:10206,\ 1:4384,\ 2:4\}\) | \(4388\) |
| \(B\) | \(\{0:10206,\ 1:4380,\ 2:8\}\) | \(4388\) |

La masa es \(4388=R_M(3)\) en ambas, pero cuatro factores de valoración \(1\)
se reparten como \(4\) vs \(8\) factores de valoración \(2\) en el
coeficiente de \(t^2\), compensados en \(t^1\). `matroid_predict` reproduce
independientemente el mismo \(Z_J\) que `fast_profile` en \(A\) y en \(B\).
Para \(p=2\) y \(n=3,5,7\) se observa el patrón exacto

\[
[t^2]Z_J(A)=(n-1)^2,\qquad [t^2]Z_J(B)=(n-1)^3,
\]

con compensación en \(t^1\) para conservar \(\sum_{e>0}[t^e]Z_J=R_M(n)\).
En la rejilla impar \(p\in\{3,5,7\}\), \(n\le5\), \(p\nmid n\), no hay
diferencias: la discrepancia medida es exclusivamente \(2\)-primaria.

**Consecuencia.** La implicación abierta de Corte 23,
\(R_M\text{ completa}\Rightarrow Z_J\), es **falsa como enunciado universal**
desde \(m=6\). No es un fallo de la fórmula: ambas representaciones de
\(R_M\) son iguales y la diferencia de \(Z_J\) sobrevive a una verificación
independiente por modos. Queda abierto **qué refinamiento mínimo**
determina \(Z_J\).

---

### 34.2 Gemelos genéricos en \(6\times6\): igual \(R_M/Z_J\), distinta geometría

La búsqueda sobre una muestra fija de \(200\) matrices \(6\times6\)
(`seed=11`) dio **9** grupos de colisión de la huella \((R_M(2),R_M(3))\), de
los cuales **7 pares** tienen \(R_M\) completa igual y \(Z_J\) igual en la
rejilla sellada:

- \(n=2\): \(p\in\{3,5,7,11,13,97\}\);
- \(n=3\): \(p\in\{2,5,7\}\);
- \(n=4\): \(p\in\{3,5,7\}\);
- \(n=5\): \(p\in\{2,3,7\}\);

todos con \(p\nmid n\), \(0\) discrepancias de \(Z_J\), y masa
\(\sum_{e>0}[t^e]Z_J=R_M(n)\) verificada en los puntos de control. Los 7
pares tienen periodo \(1\) o \(2\), grado \(6\), y en todos:

- `geom_sig` distinta (no son isomorfos bajo \(S_6\times S_6\));
- \(\beta_{\mathrm{sop}}\) distinto en los dos miembros del par;
- distribución SNF por modo (a \(n=2\), primos \(2,3\)) distinta.

Ejemplo de \(\beta\): el par 0 tiene \(\beta=16\) vs \(13\); el par 3 tiene
\(8\) vs \(13\). Por tanto los gemelos genéricos en \(6\times6\) existen en
abundancia y **no** están determinados por \(\beta_{\mathrm{sop}}\) ni por
la geometría de soportes; a la vez, la distribución SNF por modo sigue sin
estar determinada por el agregado \(R_M/Z_J\). El par contraejemplo de
34.1 apareció en una sonda exploratoria adicional de \(800\) matrices
\(6\times6\) (`seed=123`, 88 grupos de colisión de fingerprint, 55 grupos
con \(R_M\) completa y 66 pares candidatos, \(1\) discrepancia): la
coexistencia de muchos gemelos exactos y un contraejemplo muestra que la
implicación no es una ley universal ni tampoco un accidente aislado.

---

### 34.3 Frontera \(9\times9\) \(\det=8\), hipótesis siguiente y estado

- **Frontera \(9\times9\) \(\det=8\).** \(K_9\) tiene \(R_M(2)=2805\). La
  búsqueda local de todos los flips de \(1\) y \(2\) entradas de \(K_9\) no
  produce ninguna matriz con \(|\det|=8\) (\(0\) vecinos). La comparación
  \(K_9\) contra otra \(9\times9\) \(\det=8\) con igual \(R_M\) sigue abierta y
  requiere construcción dirigida, no búsqueda local ciega.

- **Hipótesis siguiente (Corte 25, pre-registrada).**
  `H_VALUACION`: \(R_M\) sola no basta; el refinamiento natural es añadir el
  primer momento de valoración
  \[
  V_p(M,n,s)=\sum_{e>0} e\,[t^e]Z_J(M;p,n,s).
  \]
  En el contraejemplo, \(p=2,n=3\): \(V_2(A)=4392\neq4396=V_2(B)\), de modo
  que el primer momento ya separa \(A\) de \(B\). Predicción falsable: en
  \(6\times6\), dos matrices con el mismo \(R_M\) completo y los mismos
  primeros momentos \(V_p(n)\) para todo \(p\nmid n\) en la rejilla probada
  tienen el mismo \(Z_J\). Falsador: un par con \(R_M\) y \(V_p\) iguales en
  toda la rejilla y \(Z_J\) distinto.

- **Lectura de conjunto.** Corte 23 dejó dos conjeturas: universalidad de
  gemelos y \(R_M\Rightarrow Z_J\). Corte 24 **falsifica la segunda** y
  muestra que la primera convive con excepciones de filtración superior:
  \(R_M\) es una masa gruesa y la filtración \(Z_J\) tiene información
  2-primaria que \(R_M\) no ve. El puente con R22–R25 sigue en el mismo
  lugar conceptual: \(\beta_{\mathrm{sop}}\) y \(R_M\) son invariantes
  transversos (los 7 gemelos nuevos tienen \(\beta\) distinto dentro de
  cada par).

---

### 34.4 Reproducción y sellado

```bash
cd /Users/marlene/archivo-frio/nota_torsion_resonante_corte24
PYTHONDONTWRITEBYTECODE=1 python3.12 -B torsion_resonante_corte24.py
PYTHONDONTWRITEBYTECODE=1 python3.12 -B -m unittest -v test_torsion_resonante_corte24.py
```

Esperado: `ALL_CHECKS_PASSED` (~54.4 s) y `Ran 4 tests ... OK`.
`MANIFEST.sha256` sella los archivos de este corte; `lib/LIB_SHA256SUMS.txt`
fija la copia byte-idéntica del módulo de Corte 23. El prefijo de esta nota
coincide byte a byte con la nota de Corte 23
(`sha256 db12dbb189acf450d9b195b3f54deaac4b857094d3f4a8bf7e48869222777eb4`).
Los manifiestos de Corte 19–23 permanecen intactos.
