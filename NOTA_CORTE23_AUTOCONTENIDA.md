# Torsión resonante — Corte 23

## Fórmula exacta de \(R_M(n)\), gemelos universales, DP de \(K_m\) y función generatriz racional

**Autor:** José Alexis Román Martínez (Alexis Román)  
**ORCID:** 0009-0001-9116-075X  
**Afiliación:** Platino Labs  
**Fecha:** 2026-12-21  
**Script reproducible:** `torsion_resonante_corte23.py`  
**Pruebas:** `test_torsion_resonante_corte23.py` (7 tests OK)  
**Salida:** `salida_corte23.txt` (`ALL_CHECKS_PASSED`)  
**Recibo:** `recibo_corte23.json`  
**SHA-256 del script:** `c23c8269afd3248a2d0df4c86eb4f5b82b8e16e20b93e1cbf86d49fa419d9319`

**Licencia:** este documento, el recibo, los numeradores \(N_M(t)\), las
salidas y los manifiestos están bajo **CC BY 4.0**. El código y los tests
(`torsion_resonante_corte23.py`, `test_torsion_resonante_corte23.py`) están
bajo **GPL-3.0-or-later**. Ver `LICENSES.md`.

> **Nota de publicación.** Este documento es la nota autocontenida del Corte
> 23. Los artefactos sellados que acompaña son copia byte a byte de los del
> archivo de trabajo: `NOTA_TORSION_RIGIDEZ_Y_APLICACIONES.md` contiene la
> nota acumulada hasta el Corte 23 (sección 33), `MANIFEST.sha256` sella los
> seis archivos originales, y `recibo_corte23.json` guarda todos los
> resultados numéricos y los numeradores \(N_M(t)\).

---

## Resumen

Para una matriz de soportes \(M\in\{0,1\}^{m\times m}\) en dimensión
\(d=m+1\), se estudia el invariante de rango-sumado

\[
R_M(n)=\sum_{q\in(\mathbb Z/n)^d}\operatorname{rank}_{\mathbb Q}(M_q),
\]

donde \(M_q\) es la submatriz activa del modo de Fourier \(q\) (filas activas y
columnas en \(Z(q)=\{c:q_c=0\}\)). El Corte 23 cierra cinco frentes:

1. **Fórmula exacta finita para \(R_M(n)\)** en términos de la matriz de
   soportes \(A=[M\mid\mathbf 1]\), con Möbius sobre rangos de submatrices y
   conteos por SNF; consecuencia: \(R_M(n)\) es un cuasipolinomio en \(n\) de
   grado \(\le m\), con periodo \(L\) que divide el lcm de los factores
   invariantes. Validada contra el recorrido directo en **15 casos**.
2. **Teorema de familia \(K_m\)** con fórmula cerrada para \(R_{K_m}(n)\),
   validada en **14 casos** directos (\(m\le 9\), \(n\le 4\)).
3. **Universalidad extendida de los gemelos** `K4/rep96` y `K5/SPARSE`:
   **41/41** pares iguales con \(s=1\) (\(p\in\{2,3,5,7,11,13,17\}\),
   \(n\in\{2,\dots,8\}\), \(p\nmid n\)) y masa \(=R_M(n)\) en **41/41**;
   **11/11** pares iguales con \(s=2,3\), incluidos \(n=8\), \(p=13,17\).
4. **DP combinatorio exacto para \(Z_J\) de \(K_m\)**, validado **8/8** contra
   `matroid_predict`; se cierran `K11 p=2,n=3` y `K13 p=3,n=2` y
   `K13 p=2,n=3`, con masas exactamente iguales a \(R_{K_m}(n)\).
5. **Jerarquía exacta y gemelos nuevos no isomorfos**: las 11 órbitas `det=4`
   se agrupan en **4 clases** por \(R_M\) completa; dentro de cada clase
   \(Z_J\) es idéntico en 13 pares \((p,n)\). Se exhiben pares nuevos
   (`A4/B4`, `A5/B5`) con igual \(R_M\) y \(Z_J\) pero distinta distribución
   SNF por modo. En una búsqueda aleatoria de 100 muestras \(4\times4\) y 100
   \(5\times5\) no apareció ningún par con mismo \(R_M\) y distinto \(Z_J\).
6. **Función generatriz racional y puente \(\beta\)**:
   \(G_M(t)=\sum_{n\ge1}R_M(n)t^n=N_M(t)/(1-t^L)^{m+1}\), verificado para
   \(n=1,\dots,60\) en los cinco casos; los numeradores \(N_M(t)\) están en el
   recibo. El defecto de soporte \(\beta_{\mathrm{sop}}=E-V+C\) es transverso a
   \(R_M\) (mismo \(R_M\) con distinto \(\beta\), y mismo \(\beta\) con distinto
   \(R_M\)).

**Conjetura abierta (no reclamada como teorema):** la implicación
\(R_M\text{ completa}\Rightarrow Z_J\) se observa sin contraejemplos en todo el
universo probado, pero **no tiene prueba general** y se registra como abierta.

---

## 1. Marco y definiciones

Sea \(M\in\{0,1\}^{m\times m}\), \(d=m+1\). La matriz de soportes es

\[
A=[M\mid\mathbf 1]\in\{0,1\}^{m\times d},
\]

donde la última columna es toda 1. Para un modo
\(q\in(\mathbb Z/n)^d\):

- \(Z(q)=\{c\in[d]:q_c=0\}\),
- \(E_q=\{j\in[m]:\sum_{c\in S_j}q_c\not\equiv0\pmod n\}\) es el conjunto de
  filas activas,
- \(M_q\) es la submatriz de soportes restringida a las filas \(E_q\) y a las
  columnas \(Z(q)\) (reindexada).

Se define

\[
R_M(n)=\sum_{q\in(\mathbb Z/n)^d}\operatorname{rank}_{\mathbb Q}(M_q).
\]

Para un primo \(p\) y una escala \(s\), el perfil polinómico \(Z_J(t)\) de
`corte23` codifica rank y torsión por modo:

\[
Z_J(t)=B_J+\sum_{q\in(\mathbb Z/n)^d}\sum_{i=1}^{\operatorname{rank}_{\mathbb Q}(M_q)}
t^{\,s+v_p(d_i(M_q))},\qquad B_J=d\,n^{d-1}(n-1),
\]

con la convención de que los factores unitarios \(v_p=0\) contribuyen a
\(t^s\), y separando las capas por exponente. La identidad de masa
(teorema estructural de SNF y Fourier) es

\[
\sum_{e\ge1}[t^e]\,Z_J(M;p,n,s)=R_M(n).
\]

---

## 2. Fórmula exacta de \(R_M(n)\) por submatrices de soportes

### 2.1 Möbius sobre rangos y SNF

Para \(S\subseteq[m]\) y \(Z\subseteq[d]\), sea
\(r_Z(S)=\operatorname{rank}_{\mathbb Q}(A_{S,Z})\). Se definen

\[
c_Z(T)=\sum_{U\subseteq T}(-1)^{|T|-|U|}r_Z(U),\qquad
g_Z(W)=\sum_{T\supseteq W}c_Z(T).
\]

Para \(W\subseteq[m]\) y \(K\subseteq[d]\), el número de soluciones
\(H_n(W,K)=\#\{q\in(\mathbb Z/n)^K:A_{W,K}q\equiv0\pmod n\}\) se calcula por
inclusión–exclusión a partir de la SNF de \(A_{W,V}\):

\[
H_n(W,K)=\sum_{V\subseteq K}(-1)^{|K|-|V|}\,
n^{|V|-\rho(W,V)}\prod_i\gcd\bigl(s_i(W,V),n\bigr),
\]

donde \(\rho(W,V)\) y \(s_i(W,V)\) son el rango y los factores invariantes
(SNF) de \(A_{W,V}\), independientes de \(n\).

### 2.2 Fórmula exacta

\[
\boxed{\;
R_M(n)=\sum_{\varnothing\ne Z\subseteq[d]}\;\sum_{W\subseteq[m]}
g_Z(W)\,(-1)^{|W|}\,H_n\bigl(W,[d]\setminus Z\bigr).
\;}
\]

**Consecuencia.** \(R_M(n)\) es un **cuasipolinomio** en \(n\) de grado \(\le m\);
su periodo \(L\) divide el mínimo común múltiplo de los factores invariantes
que aparecen en las submatrices \(A_{W,V}\).

**Validación directa:** la fórmula coincide con el recorrido directo de los
\(n^d\) modos en **15 casos** (`K4`, `K5`, `SPARSE`, `orb1`, `orb2`, `orb4`;
\(n=2,3\), y \(n=4\) para `K4`, `K5`, `SPARSE`), todos coincidentes.

### 2.3 Cuasipolinomios canónicos

Forma binomial usada:
\(R(r+kL)=\sum_j\Delta_{r,j}\binom{k}{j}\). Los \(\Delta\) completos están en
`salida_corte23.txt` y `recibo_corte23.json`.

| caso | \(L\) | grado | \(R_M(2,3,4,5,6)\) |
|---|---:|---:|---|
| K4 | 3 | 4 | `[47, 322, 1131, 2888, 6133]` |
| clase A (`orb0/SPARSE`, `orb10/K5`) | 4 | 5 | `[105, 1172, 5405, 17264, 43989]` |
| clase B (`orb1,3,9`) | 4 | 5 | `[119, 1240, 5677, 17912, 45295]` |
| clase C (`orb2,5,7`) | 4 | 5 | `[122, 1244, 5680, 17904, 45258]` |
| clase D (`orb4,6,8`) | 4 | 5 | `[125, 1268, 5761, 18096, 45633]` |

Los cinco cuasipolinomios se verificaron para \(n=1,\dots,360\) contra la
evaluación exacta de la forma SNF. `K5` y `SPARSE` tienen representaciones
simbólicas distintas (12 vs 19 términos) pero idéntica función \(R_M(n)\); lo
mismo vale para `K4` y `rep96`.

### 2.4 Teorema de familia \(K_m\)

Con \(K_m=J_m-I_m\) y

\[
N0_k=\frac{(n-1)^k+(n-1)(-1)^k}{n},\quad
X_k=(n-1)^k-N0_k,\quad
T_k=(n-1)^k(n-2)+N0_k,
\]

la fórmula cerrada es

\[
\begin{aligned}
R_{K_m}(n)={}&\sum_{z_x=0}^{m}\binom{m}{z_x}
\Bigl[(z_x+1)X_{m-z_x}+\mathbf 1_{m-z_x\ge1}N0_{m-z_x}
-\bigl(\gcd(m-z_x-1,n)-1\bigr)\Bigr]\\
&+\sum_{z=2}^{m}\binom{m}{z}\Bigl[z\,T_{m-z}+X_{m-z}\Bigr]
+m\Bigl[T_{m-1}-(n-\gcd(m-2,n))+X_{m-1}\Bigr].
\end{aligned}
\]

Validada contra recorrido directo en **14 casos** (\(m\le9\), \(n\le4\)); es un
cuasipolinomio de grado \(m\) con correcciones periódicas
\(\gcd(k-1,n)\). Valores:

- `K4`: `[47, 322, 1131, 2888, 6133]`
- `K5`: `[105, 1172, 5405, 17264, 43989]`
- `K6`: `[255, 4034, 24997, 99796, 305685]`
- `K9`: `[2805, 150200, 2212905, 17368000, 92430157]`
- `K10`: `[6143, 490690, 9653985, 94863344, 606599941]`
- `K11`: `[13299, 1591592, 41808065, 514220740, 3950074407]`
- `K13`: `[61425, 16463720, 770548025, 14838883752, 164418191847]`

---

## 3. Gemelos: universalidad extendida

Se amplió la rejilla de los dos pares gemelos `K4/rep96` (`det3`) y
`K5/SPARSE` (`det4`):

- **Rejilla \(s=1\):** \(p\in\{2,3,5,7,11,13,17\}\), \(n\in\{2,\dots,8\}\) con
  \(p\nmid n\) → **41 pares**. En ambos pares: **41/41 iguales** y la
  identidad de masa \(\sum_{e>0}[t^e]Z_J=R_M(n)\) se cumple en **41/41**.
- **\(s=2\) y \(s=3\):** **11 pares**, incluidos \((p,n)=(13,8)\) y
  \((17,8)\) → **11/11 iguales** en `det3` y `det4` para \(s=2\) y \(s=3\).
- Valores nuevos (`det4`, `p=13`, `n=8`):
  \(Z_J(s=3)=1376256+190009t^3\); \(Z_J(s=1)=1376256+190009t\), con
  \(190009=R_M(8)\) (clase A). No hay término de torsión superior en \(p=13\)
  en esos modos.

**Demarcación:** no hay contraejemplos en la rejilla probada
(\(s\le3\), \(p\le17\), \(n\le8\)); la universalidad para todo \((p,n,s)\) es
**conjetura empírica**, no teorema.

---

## 4. DP exacto para \(Z_J\) de \(K_m\)

Para un modo \(q=(x_0,\dots,x_{m-1},y)\) de \(K_m\), la matriz activa sobre
\(Z\) sólo depende de \(z=|Z|\), del número \(a\) de filas «todas-1» y del
número \(b\) de filas «todas-1 salvo una columna». Un DP sobre la suma módulo
\(n\) y \(t=\#\{j:x_j=Q\}\) para \(Q\in(\mathbb Z/n)^\*\) cuenta los modos sin
recorrer \(n^d\).

**Validación:** DP vs `matroid_predict` en **8/8** casos (incluye \(s=2\)).

| caso | \(d\) | \(Z_J\) completo | masa \(=R_{K_m}(n)\) | capa especial | capas intermedias \(e>0\) |
|---|---:|---|---:|---|---|
| K9 p2 n3 | 10 | `393660+149958t+240t²+2t⁴` | 150200 | `16t+2t⁴` | `149942t+240t²` |
| K10 p3 n2 | 11 | `11264+5932t+210t²+t³` | 6143 | `9t+t³` | `5923t+210t²` |
| K11 p5 n2 | 12 | `24576+13298t+t²` | 13299 | `10t+t²` | `13288t` |
| **K11 p2 n3** | 12 | `4251528+1590226t+332t²+924t³+110t⁴` | 1591592 | `20t+2t²` | `1590206t+330t²+924t³+110t⁴` |
| K13 p3 n2 | 14 | `114688+59708t+1717t²` | 61425 | `12t+t²` | `59696t+1716t²` |
| **K13 p2 n3** | 14 | `44641044+16457556t+3588t²+2576t³` | 16463720 | `24t+2t³` | `16457532t+3588t²+2574t³` |

También se verificó:

\[
\operatorname{SNF}(K_{11},p=2)=[0^{10},1],\quad
\operatorname{SNF}(K_{13},p=3)=[0^{12},1],\quad
\operatorname{SNF}(K_{13},p=2)=[0^{12},2].
\]

**Lecturas:**

- \(v_p(m-1)\) fija el exponente máximo de la **capa especial**
  (\(\operatorname{SNF}_p(K_m)=[0^{m-1},v_p(m-1)]\)): K11 p2
  \(v_2(10)=1\Rightarrow\) especial hasta \(t^2\); K13 p2
  \(v_2(12)=2\Rightarrow\) hasta \(t^3\); K13 p3 \(v_3(12)=1\Rightarrow\) hasta
  \(t^2\).
- Las **capas intermedias** pueden superar a la especial y dependen de la
  geometría de los estratos activos: K11 p2 tiene \(t^3:924\) y \(t^4:110\)
  intermedios ausentes del especial; K13 p2 tiene tope \(t^3\) y **no**
  \(t^4\); K13 p3 tiene tope \(t^2\).

---

## 5. Jerarquía exacta, 11 órbitas y gemelos nuevos

Se usan las 11 matrices representantes de las órbitas `det=4` de Corte 21
(`ORBITS_DET4`, `canon5` distintas), agrupadas por la función \(R_M(n)\)
**completa** (no sólo \(n=2,3,4\)):

| clase | órbitas | unos | \(R_M(2..6)\) |
|---|---|---|---|
| A | `[0, 10]` | `[12, 20]` | `[105, 1172, 5405, 17264, 43989]` |
| B | `[1, 3, 9]` | `[12, 14, 16]` | `[119, 1240, 5677, 17912, 45295]` |
| C | `[2, 5, 7]` | `[14, 14, 16]` | `[122, 1244, 5680, 17904, 45258]` |
| D | `[4, 6, 8]` | `[14, 14, 16]` | `[125, 1268, 5761, 18096, 45633]` |

Dentro de cada clase, \(Z_J\) es idéntico en los **13 pares** \((p,n)\)
probados (primos hasta 17, \(n\le7\); `diffs=[]`) y la masa coincide con
\(R_M(n)\) en las 11 órbitas × 13 pares.

### 5.1 Gemelos nuevos no isomorfos

Dos pares de matrices con geometría distinta (distinto número de unos y de
filas/columnas) comparten \(R_M(n)\) completa y el mismo \(Z_J\):

- **4×4:**

  ```
  A4 = [[1,1,0,0],[0,1,1,1],[0,0,1,0],[0,0,0,0]]   (6 unos)
  B4 = [[1,1,1,0],[0,0,1,1],[1,1,1,0],[1,0,1,1]]   (11 unos)
  ```

  \(R_M(2..5)=[40,288,1032,2680]\) en ambos; \(Z_J\) igual en **14 pares**
  \((p,n)\) (incluye \(p=13,n=8\)) y \(s=2\); la distribución SNF por modo es
  distinta (3 vs 3 tipos, distintos conteos).

- **5×5:**

  ```
  A5 = [[1,0,1,1,1],[1,1,0,1,1],[0,0,1,0,1],[1,0,1,1,1],[0,1,0,0,0]]
  B5 = [[1,1,1,0,1],[1,1,0,0,0],[1,1,0,0,0],[1,1,1,1,1],[1,0,1,1,0]]
  ```

  \(R_M(2..5)=[103,1112,5253,16888]\); \(Z_J\) igual en los mismos **14
  pares** y \(s=2\); distribución SNF por modo distinta (4 vs 4 tipos).

### 5.2 Búsqueda aleatoria y estado de la implicación

Con semillas fijas:

- 4×4 (100 muestras): 34 firmas \(R_M\) distintas, 66 muestras repetidas,
  215 pares colisionados, **181 con geometría distinta**, y **0** pares con
  mismo \(R_M\) y distinto \(Z_J\).
- 5×5 (100 muestras): 77 firmas, 23 muestras repetidas, 31 pares, 28
  geométricamente distintos, **0** con distinto \(Z_J\).

**Respuesta empírica:** en todo el universo probado, \(R_M\) completa implica
\(Z_J\); no se encontró contraejemplo. **No hay prueba general**: queda
abierto si \(R_M\Rightarrow Z_J\) es teorema. Los estratos SNF por modo **no**
quedan determinados (los gemelos nuevos lo prueban). El candidato
`K9 vs otro det=8` exige comparar matrices \(9\times9\) de igual dimensión
(no \(6\times6\)) y se difiere por coste de la forma simbólica para \(m=9\).

---

## 6. Función generatriz racional y puente con \(\beta\)

### 6.1 Serie racional

De la cuasipolinomialidad con periodo \(L\) y grado \(\le m\):

\[
G_M(t)=\sum_{n\ge1}R_M(n)\,t^n=\frac{N_M(t)}{(1-t^L)^{m+1}},
\qquad
L=4,m=5\ (\det4),\quad L=3,m=4\ (\mathrm{K4}).
\]

Los numeradores \(N_M(t)\) se extrajeron de los \(\Delta\) canónicos y la
expansión racional se verificó para \(n=1,\dots,60\) en los cinco casos (K4 y
clases A–D). Para K4, con denominador \((1-t^3)^5\):

\[
N_{K4}(t)=\sum_{k=2}^{15}c_k t^k,\qquad
(c_2,\dots,c_{15})=(47,322,1131,2653,4523,5877,5889,4569,2673,1135,305,39,-4,1).
\]

Los numeradores de las cuatro clases `det4` están en `recibo_corte23.json`
(sección `funcion_generatriz`).

### 6.2 Defecto de proyección \(\beta_{\mathrm{sop}}\)

En la matriz de soportes \(A\), sea el grafo bipartito soportes × coordenadas
con \(E=\sum A_{ij}\), \(V=m+d\), \(C\) componentes conexas, y

\[
\beta_{\mathrm{sop}}(A)=E-V+C.
\]

Resultados:

- **Mismo \(R_M\), distinto \(\beta\):** `K4` y `rep96` comparten \(R_M\) y
  \(Z_J\), pero \(\beta(K_4)=8\) y \(\beta(\text{rep96})=5\).
- **Mismo \(\beta\), distinto \(R_M\):** `orb0` y `orb1` tienen ambos
  \(\beta=7\), pero \(R_{\text{orb0}}(2..4)=[105,1172,5405]\) frente a
  \(R_{\text{orb1}}(2..4)=[119,1240,5677]\).

Por tanto \(\beta_{\mathrm{sop}}\) y \(R_M\) son invariantes **transversos**:
no se determinan mutuamente y no hay identidad entre ellos. El puente es
conceptual: \(\beta\) cuenta ciclos ocultos de la incidencia y \(R_M\) cuenta
masa de rangos activos torsibles.

---

## 7. Reproducción

```bash
cd corte23
shasum -a 256 -c MANIFEST.sha256

PYTHONDONTWRITEBYTECODE=1 python3.12 -B torsion_resonante_corte23.py
# → salida_corte23.txt con ALL_CHECKS_PASSED (~38.9 s)

PYTHONDONTWRITEBYTECODE=1 python3.12 -B \
  -m unittest -v test_torsion_resonante_corte23.py
# → Ran 7 tests ... OK (~3.6 s)
```

En otra máquina basta `python3.12 -B`. El script usa sólo la biblioteca
estándar, enteros exactos y cero `float`. La ejecución completa reescribe
`salida_corte23.txt` y `recibo_corte23.json`; el `MANIFEST.sha256` original
sella los archivos de la edición sellada (el campo `tiempo_total_s` del
recibo es el único valor dependiente del reloj).

---

## 8. Límites y conjeturas abiertas

1. **Abierto principal:** \(R_M\text{ completa}\Rightarrow Z_J\) es una
   regularidad empírica (0 contraejemplos en búsqueda aleatoria \(4\times4\)
   y \(5\times5\) y en las 11 órbitas), **sin prueba general**. No se reclama
   como teorema.
2. **Universalidad de gemelos:** la isospectralidad de `K4/rep96` y
   `K5/SPARSE` (y de los gemelos nuevos) se sostiene en toda la rejilla
   probada (\(s\le3\), \(p\le17\), \(n\le8\)), pero sigue siendo conjetura
   acotada.
3. **Estratos SNF:** la distribución de SNF por modo no está determinada por
   \(R_M\) (los gemelos nuevos tienen distribuciones distintas con igual
   \(R_M\) y \(Z_J\)).
4. **Coste:** la extensión de la fórmula por submatrices a \(m=6\) es
   \(O(3^d3^m)\) y la comparación \(9\times9\) de `det=8` queda para Corte 24.

**Proyección falsable Corte 24:** (1) probar o refutar
\(R_M\Rightarrow Z_J\) con un par \(9\times9\) `det=8`; (2) probar la
isospectralidad universal de gemelos para todo \(p\nmid n,s\); (3) extender la
fórmula de \(R_M\) a \(m=6\) y clasificar órbitas `det=8/det=9`; (4) sustituir
el DP de \(K_m\) por una fórmula de momentos análoga a \(R_{K_m}(n)\),
incluyendo las capas intermedias.

---

## 9. Materiales y cita

- **Repositorio:** <https://github.com/alexisromtz-lab/torsion-resonante-corte23>
  (tag `v1.0.0`).
- **DOI Zenodo (v1.0.0):**
  [10.5281/zenodo.25540905](https://doi.org/10.5281/zenodo.25540905) ·
  **DOI de concepto:**
  [10.5281/zenodo.25540904](https://doi.org/10.5281/zenodo.25540904) ·
  **Registro:** <https://zenodo.org/records/25540905>.
- **Licencia:** código y tests `GPL-3.0-or-later`; nota, recibo, numeradores
  \(N_M(t)\), salidas y manifiestos `CC-BY-4.0`.
