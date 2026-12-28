# Corte 25 (exploratorio) — autopsia de (A,B), geometría proyectiva sobre F2 y afilado de `H_VALUACION`

**Fecha:** 2026-12-22
**Estado:** exploratorio, **no sellado**; no modifica Corte 23 ni Corte 24.
**Base:** Corte 24 (`archivo-frio/nota_torsion_resonante_corte24/`, contraejemplo
\(6\times6\) `A,B` con \(R_M\) completa igual y \(Z_J\) 2-primario distinto).
**Script reproducible:** `autopsia_AB_corte25.py` (Python 3.12 `-B`, stdlib,
se apoya en `lib/torsion_resonante_corte23.py` de Corte 24).

---

## 1. Autopsia de (A,B) en \(p=2\): qué submatriz de soporte produce \(4\) vs \(8\)

### 1.1 Datos exactos

\[
A=\begin{pmatrix}0&0&1&1&0&1\\1&0&1&1&0&1\\0&1&0&1&0&0\\0&1&0&0&1&0\\1&0&0&1&1&1\\1&0&0&0&1&0\end{pmatrix},
\qquad
B=\begin{pmatrix}1&0&1&0&1&1\\0&1&0&1&1&0\\0&1&0&1&1&1\\0&0&1&0&1&0\\1&0&1&0&0&0\\1&1&0&0&0&0\end{pmatrix}.
\]

Igualdad de \(R_M\): periodo \(1\), grado \(6\), y
\[
R_A(2..8)=R_B(2..8)=[281,4388,26697,105008,318185,808836,1811033],
\]
con curva \(R_M(1..60)\) idéntica.

En \(p=2\):

| \(n\) | \(Z_J(A)\) | \((M_0,V,W)_A\) | \(Z_J(B)\) | \((M_0,V,W)_B\) |
|---:|---|---|---|---|
| 3 | `{0:10206, 1:4384, 2:4}` | `(4388, 4392, 4400)` | `{0:10206, 1:4380, 2:8}` | `(4388, 4396, 4412)` |
| 5 | `{0:437500, 1:104992, 2:16}` | `(105008, 105024, 105056)` | `{0:437500, 1:104944, 2:64}` | `(105008, 105072, 105200)` |
| 7 | `{0:4941258, 1:808800, 2:36}` | `(808836, 808872, 808944)` | `{0:4941258, 1:808620, 2:216}` | `(808836, 809052, 809484)` |

donde \(M_0=\sum_{e>0}c_e=R_M(n)\), \(V=\sum e c_e\) y \(W=\sum e^2 c_e\).
Patrón confirmado:
\[
[t^2]Z_J(A)=(n-1)^2,\qquad [t^2]Z_J(B)=(n-1)^3.
\]

### 1.2 Familias de modos que aportan \(t^2\)

Cada familia es un par \((Z,E)\) de coordenadas nulas y filas activas; la
submatriz activa \(M_q\) restringida a \(Z\) tiene SNF con un único factor
par (`[..., 2]`) en todos los casos.

**A**: todas las familias tienen \(Z=(1,2,3,4)\) (\(|Z|=4\)), filas activas
`(0,1,2,3,4)` o `(1,2,3,4)`, y submatriz testigo (descartando la fila
duplicada) de \(4\times4\):

\[
T_A=\begin{pmatrix}0&1&1&0\\1&0&1&0\\1&0&0&1\\0&0&1&1\end{pmatrix},
\quad \operatorname{SNF}(T_A)=[1,1,1,2],\quad \det=\pm2.
\]

Conteos exactos: `(0,1,2,3,4)` aporta \((n-1)(n-2)\) y `(1,2,3,4)` aporta
\((n-1)\). Total \((n-1)^2\).

**B**: todas las familias tienen \(Z=(0,1,4)\) (\(|Z|=3\)) y filas activas
`(0,1,2,5)`, `(0,1,5)` o `(0,2,5)`, con submatriz testigo:

\[
T_B=\begin{pmatrix}1&0&1\\0&1&1\\1&1&0\end{pmatrix},
\quad \operatorname{SNF}(T_B)=[1,1,2],\quad \det=-2.
\]

Conteos exactos:
`(0,1,2,5)` aporta \((n-1)(n-2)^2\),
`(0,1,5)` aporta \((n-1)(n-2)\),
`(0,2,5)` aporta \((n-1)^2\).
Total
\[
(n-1)(n-2)^2+(n-1)(n-2)+(n-1)^2=(n-1)^3.
\]

### 1.3 Lectura combinacional: el ciclo impar y la tercera coordenada libre

Las filas de \(T_A\) (sin duplicado) son las aristas
\(\{2,3\},\{1,3\},\{1,4\},\{3,4\}\) sobre las columnas \(Z\): un triángulo
\(\{1,3,4\}\) más una arista colgante \(\{2,3\}\) (columna 2). Las filas de
\(T_B\) son exactamente las tres aristas del triángulo sobre
\(\{0,1,4\}\): \(\{0,4\},\{1,4\},\{0,1\}\).

En ambos casos:

* la suma de las tres filas del triángulo es \(0 \pmod 2\) (dependencia de
  paridad, un circuito binario de tamaño 3; en \(F_2^3\) son los tres puntos
  no nulos de una recta proyectiva \(PG(1,2)\));
* sobre \(\mathbb Z\), esa misma suma es \(2\cdot(1,1,1)\) (o su versión en 4
  columnas \(2\cdot(0,1,1,1)\)), lo que produce **un único factor 2** en el
  SNF: `rank_F2 = rank_Q - 1`, `nullity_F2 = 1`, `det = ±2`;
* la diferencia `4` vs `8` no cambia el SNF local (`[...,2]` en ambos):
  cambia el **número de modos** \(q\) que realizan ese patrón.

La multiplicidad exacta sale de la dimensión de la celda de Fourier:
para \(W=\complement Z\) (coordenadas libres), las filas inactivas imponen
ecuaciones lineales \(q\cdot S_j\equiv0\pmod n\) en \(q|_W\). El grado máximo
\(k\) del número de soluciones es
\[
k=|W|-\operatorname{rank}\bigl(\{\text{filas inactivas}|_W\}\bigr).
\]
* En **A**: \(|W|=3\) (`W={0,5,6}`) y la fila 5 inactiva impone
  \(q_0+q_6=0\): \(k\le 2\). La columna extra 2 (arista colgante) está en
  \(Z\), consume una coordenada libre y baja el grado a 2.
* En **B**: \(|W|=4\) (`W={2,3,5,6}`) y las filas 3,4 (duplicadas sobre \(W\))
  imponen una sola ecuación \(q_2+q_6=0\): \(k=3\). El triángulo puro no
  tiene columna colgante; conserva las tres coordenadas libres
  (la "tercera coordenada libre" que da \((n-1)^3\)).

La misma lectura aparece en los cuatro pares de la muestra de 4 000 que se
inspeccionaron (ver §2): en todos, la diferencia viene de familias con SNF
`[...,2]` (triángulos) y multiplicidad distinta.

### 1.4 Submatrices con \(t^3\): el siguiente piso 2-ádico

En matrices \(6\times6\) aleatorias, `[t^3]Z_J>0` aparece cuando una
submatriz activa tiene un factor invariante divisible por \(4\). Ejemplo:
la matriz \(M(69)\) del banco `seed=777` tiene
\(\operatorname{SNF}(M)=[1,1,1,1,1,4]\), \(\det=4\). Su dependencia mód 2 es
la misma clase de circuito de 3 filas: el núcleo izquierdo mód 2 es
\(b=[1,0,1,1,0,0]\) y
\[
b^{\mathsf T}M=2w,\qquad w=(0,1,1,1,1,1).
\]
El vector \(w\) escapa de la hiperplano fila mód 2: \(b\cdot w\equiv1\pmod2\).
Este segundo levantamiento es el que produce \(v_2=2\) y por tanto \(t^3\)
(con multiplicidad \(n-1\) por los modos \(q_6\ne0\)). En la muestra de
20 000 matrices \(6\times6\) (`n=3,p=2`), 264 tuvieron exponente máximo
\(\ge 3\) (262 con máximo 3, 2 con máximo 4, estos últimos con soporte
completo `{t^1,t^2,t^3,t^4}`).

---

## 2. Afilado de `H_VALUACION` (Corte 25)

### 2.1 Por qué `V_p` no puede fallar con soporte en dos exponentes

Si \(Z_J\) sólo tiene masa positiva en \(t^1,t^2\), con
\(c_1+c_2=M_0\) y \(c_1+2c_2=V_p\), el sistema de \(2\times2\) determina
\((c_1,c_2)\) unívocamente. En efecto, para el par \((A,B)\):
\[
V_2(A)-V_2(B)=-4\ (n=3),\quad -48\ (n=5),\quad -180\ (n=7),
\]
y también \(W_2\) los separa. Para tener un falsador de
\((R_M,V_p)\) hace falta **al menos tres exponentes positivos activos**.

Con soporte en \(\{t^1,t^2,t^3\}\), la diferencia de perfiles con igual masa
y igual primer momento satisface
\[
\delta_1+\delta_2+\delta_3=0,\qquad
\delta_1+2\delta_2+3\delta_3=0
\Rightarrow
(\delta_1,\delta_2,\delta_3)=k\,(1,-2,1).
\]
Por tanto el falsador mínimo debe tener un perfil que gane \(k\) en \(t^3\),
pierda \(2k\) en \(t^2\) y gane \(k\) en \(t^1\) (con \(k\ge1\); en \(p=2\),
\(k\) suele ser múltiplo de \(n-1\)).

Si se añade el segundo momento \(W_p=\sum e^2c_e\), la ambigüedad con soporte
en \(\{t^1,t^2,t^3,t^4\}\) es el vector de diferencias finitas
\[
(1,-3,3,-1),
\]
ortogonal a \(1,e,e^2\). Los dos ejemplos con \(t^4\) hallados (`seed=99991`)
tienen soporte `{1,2,3,4}` completo y son el banco natural para probar
`(R_M,V_p,W_p)`.

### 2.2 Búsqueda de falsadores de `H_VALUACION` en \(6\times6\) y \(7\times7\)

Criterio de filtro: huella \((R_M(2),R_M(3))\) colisionada → igualdad de
\(R_M\) completa (curva \(n=1..360\)) → comparación de \(Z_J\) en
\(p=2,n=3\) y de \(V_2\).

| muestra | matrices | grupos colisión huella | mats en colisión | grupos \(R_M\) completa | pares \(Z_J\) igual | pares \(Z_J\) distinto | mismo \(V_2\) | con \(t^3\) y distinto |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| \(6\times6\) seed=123 (Corte 24) | 800 | 88 | 196 | 55 | 65 | 1 (A,B) | 0 | 0 |
| \(6\times6\) seed=424242 | 4 000 | 964 | 2 724 | 732 | 1 434 | 41 | 0 | 0 |
| \(6\times6\) seed=99991 | 20 000 | 3 290 | — | — | 571* | 8 | 0 | 0 |
| \(7\times7\) seed=777001 | 3 000 | 116 | 29⸸ | — | 0 | 0 | 0 | 0 |
| \(6\times6\) cond. \(4\mid\det\) | 300 | 19 | — | — | 0 | 0 | 0 | 0 |

\* Sólo en los 115 grupos de colisión que contienen alguna matriz con \(t^3\)+
(533 matrices; 264 matrices con exponente máximo \(\ge3\) en la muestra
completa).  
⸸ Grupos "interesantes" (con al menos una matriz con \(t^3\)+): 14 grupos,
29 matrices; sobre esas 29 se hizo la pasada \(R_M\) completa (sin pares).

**Resultado:** en 24 000 matrices \(6\times6\) no apareció ningún par con
\(R_M\) completo igual, \(V_2\) igual y \(Z_J\) distinto; los 49 pares con
\(R_M\) igual y \(Z_J\) distinto tienen soporte binario \(\{t^1,t^2\}\) en
\(n=3,p=2\) y quedan separados por el primer momento. En \(7\times7\) el
espacio de colisiones es más escaso y no hubo pares. `H_VALUACION` **no
queda falsada** en esta búsqueda; su falsador hay que construirlo
deliberadamente (perfil con \(\delta=(k,-2k,k)\)) o buscarlo en \(m\ge7\)
con mucho mayor muestreo.

### 2.3 Reformulación natural por momentos

Definición: para \(r\ge0\),
\[
M_r(M,n,p)=\sum_{e>0} e^r\,[t^e]Z_J(M;p,n,s=1).
\]
\(M_0=R_M(n)\). Las primeras dos capas determinan cualquier perfil con
soporte en dos exponentes; \(M_0,M_1,M_2\) determinan soporte en tres.
`H_MOMENTOS_2`: mismo \(R_M\) completo, mismo \(V_p=M_1\) y mismo
\(W_p=M_2\) para todo \(p\nmid n\) en la rejilla ⇒ mismo \(Z_J\).
Falsador mínimo: perfil diferencia \(\propto(1,-3,3,-1)\) sobre cuatro
exponentes activos. Es una hipótesis más fina y falsable que `H_VALUACION`.

---

## 3. Geometría proyectiva que empieza a tomar forma

1. **Circuito binario = recta proyectiva.** La submatriz testigo
   \(T_B\) tiene tres filas que son los tres puntos no nulos de un
   subespacio 2D de \(F_2^3\): una recta proyectiva \(PG(1,2)\). El
   `nullity_F2 = 1` es exactamente la dimensión del espacio de ciclos del
   grafo de soportes (el defecto \(\beta_{\mathrm{sop}}=E-V+C\) de Cortes
   21–23) restringido al modo. El factor 2 del SNF es la obstrucción
   entera del levantamiento de esa dependencia mod 2.
2. **Bandera de levantamientos 2-ádicos.** El valor \(v_2\) de cada factor
   invariante mide cuántos niveles de levantamiento sobre \(F_2\) hacen
   falta: \(v_2=1\) = circuito mód 2 que ya se realiza; \(v_2=2\) = el
   levantado \(b^{\mathsf T}M=2w\) cae fuera del hiperplano fila mód 2
   (\(w\notin \langle M\rangle_{F_2}\)); \(v_2=3\) = una bandera
   \(F_2\subset\text{hiperplano}\subset\cdots\) de subespacios
   proyectivos. Las matrices \(6\times6\) de determinante \(4\) u \(8\)
   realizan los primeros peldaños de esa bandera.
3. **Dualidad estrato de Fourier ↔ ciclo.** La multiplicidad de cada
   contribución \(t^{1+v_2}\) es el número de puntos de una celda del
   toroide \((\mathbb Z/n)^d\) de dimensión
   \(k=|W|-\mathrm{rank}(\text{filas inactivas}|_W)\); el ciclo binario
   vive en el estrato \(Z\) y su "liberación" dual da \((n-1)^k\). A y B
   tienen el mismo ciclo pero distinta codimensión (2 vs 3).
4. **Puente con R22–R25.** Allí el criterio `rect∧wc` se decide por la
   proyección característica del subgrupo en el grupo proyectivo
   \(P(C_{p-1}^3)\); aquí el criterio de torsión 2-primaria se decide por
   un circuito proyectivo en \(PG(d-1,F_2)\) y su bandera de
   levantamientos. En ambos el defecto de ciclos ocultos (\(\beta\)) es la
   primera capa; las siguientes capas son obstrucciones proyectivas
   (subgrupos características / banderas 2-ádicas).

## 4. Frentes abiertos sugeridos

1. **Falsador constructivo de `H_VALUACION`:** buscar en \(6\times6\) una
   pareja con \(R_M\) completa igual y diferencia de perfiles
   \((k,-2k,k)\) en \((t^1,t^2,t^3)\); o forzar en \(m=7,8\) una
   submatriz de determinante \(4\) y un ciclo de triángulos competidores.
2. **Ley de ciclos proyectivos:** formalizar
   \[
   [t^2]Z_J(M;p=2,n)=
   \sum_{\substack{C\text{ circuito 3-filas}\\
   \det(\pm2)}} (n-1)^{k_C} + \text{términos de inclusión-exclusión}
   \]
   y probarla en \(m=6,7\) contra `matroid_predict`.
3. **Bandera 2-ádica:** caracterizar \(v_2\ge2\) por la condición
   \(w\notin\langle M\rangle_{F_2}\) en el levantado del circuito, y
   \(v_2\ge3\) por la bandera siguiente; contrastar con los dos ejemplos
   con \(t^4\).
4. **No publicar aún:** el paquete Corte 23 + Corte 24 sigue siendo la
   historia completa; este corte es exploratorio y no tiene falsador cerrado.

---

## Reproducción

```bash
PYTHONDONTWRITEBYTECODE=1 python3.12 -B \
  /Users/marlene/archivo-frio/nota_torsion_resonante_corte25_exploracion/autopsia_AB_corte25.py
```

No se tocaron `archivo-frio/nota_torsion_resonante_corte23/` ni
`archivo-frio/nota_torsion_resonante_corte24/` ni sus manifiestos.
