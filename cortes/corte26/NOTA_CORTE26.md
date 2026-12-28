# Corte 26 — Lema exacto de celda de Fourier, corrección del criterio de levantamiento (kernel derecho) y búsqueda constructiva del falsador de `H_VALUACION`

**Fecha:** 2026-12-22
**Estado:** cerrado y sellado por `MANIFEST.sha256`.
**Base:** Corte 24 (`archivo-frio/nota_torsion_resonante_corte24/`) y autopsia exploratoria Corte 25 (`archivo-frio/nota_torsion_resonante_corte25_exploracion/`).
**Script reproducible:** `torsion_resonante_corte26.py` (Python 3.12 `-B`, stdlib, enteros exactos, cero float; 2.88 s en modo base).
**Librería:** `lib/torsion_resonante_corte23.py` (copia byte-idéntica de Corte 23, sha256 `c23c8269afd3248a2d0df4c86eb4f5b82b8e16e20b93e1cbf86d49fa419d9319`).

---

## 1. Resumen ejecutivo

Tres resultados nuevos:

1. **Lema de celda de Fourier (sellado).** Para cada familia de modos \(F=(Z,A)\) —coordenadas nulas \(Z\) y filas activas \(A\)— el número exacto de modos \(N_F(n)\) es una suma de inclusión-exclusión explícita y tiene grado
   \[
   k_F = |W| - \operatorname{rank}_{\mathbb Q}(B_F|_W),\qquad W=[d]\setminus Z,
   \]
   donde \(B_F\) son las filas inactivas restringidas a \(W\). Esto unifica en una sola fórmula \((n-1)^2\) en \(A\) y \((n-1)^3\) en \(B\).
2. **Corrección del criterio de levantamiento de Corte 25.** La nota de Corte 25 afirmaba que \(b\cdot w\equiv1\pmod2\) abre la capa \(4\)-primaria. Es falso en dos sentidos: (i) el vector relevante no es el kernel izquierdo \(b\) sino el **kernel derecho** \(r\) de \(M\bmod2\); (ii) la dirección es la opuesta: \(w\cdot r\equiv1\) **bloquea** el levantamiento y fuerza \(v_2=1\); \(w\cdot r\equiv0\) lo permite y abre \(v_2\ge2\). En el testigo \(M_{69}\), \(b\cdot w=2\equiv0\), no \(1\).
3. **Falsador constructivo de `H_VALUACION` (no aparece).** El átomo local \((+1,-2,+1)\) sí existe en \(5\times5\): \(K_5\) vs \(W_5\) (ambos \(\det=4\)) tienen vectores de valoraciones \([0,0,0,0,2]\) vs \([0,0,0,1,1]\), con diferencia exacta en \(\{t^1,t^2,t^3\}\) igual a \(-(1,-2,1)\). Lo que no se encontró fue un empotramiento de ese átomo en un par con \(R_M\) completo igual y mismo \(V_2\). Sondeos: extensiones de \(K_5\), vecinos dist-2 de \(M_{69}\), padding simétrico \(8\times8\) de \((A,B)\), bloque \(11\times11\) y duplicaciones. `H_VALUACION` queda **no falsada** por estos caminos; la obstrucción es de empotramiento global (\(R_M\)), no de SNF local.

---

## 2. Lema de celda de Fourier

### 2.1 Enunciado

Sea \(M\) una matriz \(m\times m\) en \(\{0,1\}\) con soportes \(S_j\subseteq[d]\), \(d=m+1\), \(S_j=\{c:M_{jc}=1\}\cup\{d-1\}\). Para \(n\ge2\) y \(q\in(\mathbb Z/n\mathbb Z)^d\), definir
\[
Z(q)=\{c:q_c=0\},\qquad A(q)=\Big\{j:\sum_{c\in S_j}q_c\not\equiv0\pmod n\Big\}.
\]
Para un par \(F=(Z,A)\) con \(A\subseteq[m]\), sea \(N_F(n)=\#\{q:Z(q)=Z,\ A(q)=A\}\). Sea \(I=[m]\setminus A\), \(W=[d]\setminus Z\), y sea \(B_F\) la matriz cuyas filas son las restricciones a \(W\) de las filas \(j\in I\). Entonces:

**(a) Conteo exacto.**
\[
N_F(n)=\sum_{U\subseteq W}(-1)^{|U|}\sum_{T\subseteq A}(-1)^{|T|}
 n^{\,|W\setminus U|-r(C_{T,U})}\prod_{s\in\operatorname{SNF}^*(C_{T,U})}\gcd(s,n),
\]
donde \(C_{T,U}\) es la restricción a \(W\setminus U\) de las filas \(I\cup T\), \(r(C)\) su rango sobre \(\mathbb Q\) y \(\operatorname{SNF}^*(C)\) sus invariantes de Smith no nulos.

**(b) Grado.** En cada clase de residuo módulo el período de \(N_F\), el grado en \(n\) es
\[
\deg N_F \le k_F := |W|-\operatorname{rank}_{\mathbb Q}(B_F);
\]
la contribución de mayor grado viene del término \(U=T=\varnothing\): \(n^{k_F}\prod\gcd(s_i(B_F),n)\). En todas las familias realizadas y medidas en Corte 24–26 se tiene igualdad \(\deg N_F=k_F\).

**(c) Coeficiente \([t^2]\) para \(p=2,s=1\).** Sea \(M_F\) la submatriz activa: filas \(A\) restringidas a columnas \(Z\). Entonces
\[
[t^2]Z_J(M;2,n,1)=\sum_{F=(Z,A)} c_F\,N_F(n),
\qquad c_F=\#\{\text{factores invariantes de }M_F\text{ con }v_2=1\}.
\]

### 2.2 Prueba corta

Para (a): inclusion-exclusion sobre coordenadas \(U\subseteq W\) que se fijan a cero y sobre filas activas \(T\subseteq A\) que se fuerzan a cero. El número de soluciones de \(Cy=0\) en \((\mathbb Z/n)^{r}\) es \(n^{r-\operatorname{rank}C}\prod\gcd(s_i(C),n)\) por la forma de Smith.

Para (b): en cada término, quitar \(|U|\) columnas baja el rango como mucho \(|U|\); añadir filas \(T\) no baja el rango. Por tanto \(|W\setminus U|-r(C_{T,U})\le |W|-r(B_F)=k_F\), con igualdad solo en el término principal \(U=T=\varnothing\).

Para (c): un modo de la familia \(F\) aporta a \(Z_J(t)\) tantos factores \(t^{1+v}\) como factores invariantes de \(M_F\) tengan valoración \(v\); sumar sobre los modos da el coeficiente indicado.

### 2.3 Verificación exacta en \(A,B,M_{69}\)

`fast_profile` a \(n=3,p=2\) reproduce:
\[
Z_J(A)=\{0:10206,\ 1:4384,\ 2:4\},\qquad
Z_J(B)=\{0:10206,\ 1:4380,\ 2:8\}.
\]

**A** (\(Z=(1,2,3,4)\), \(|W|=3\)):

| filas activas | SNF\(_p\) activa | \(k\) | \(N_F(2,3,4,5,7)\) | fórmula |
|---|---|---:|---|---|
| `(0,1,2,3,4)` | `(1,)` | 2 | `[0,2,6,12,30]` | \((n-1)(n-2)\) |
| `(1,2,3,4)` | `(1,)` | 1 | `[1,2,3,4,6]` | \((n-1)\) |

Suma: \((n-1)(n-2)+(n-1)=(n-1)^2=[t^2]Z_J(A)\).

**B** (\(Z=(0,1,4)\), \(|W|=4\)):

| filas activas | SNF\(_p\) activa | \(k\) | \(N_F(2,3,4,5,7)\) | fórmula |
|---|---|---:|---|---|
| `(0,1,2,5)` | `(1,)` | 3 | `[0,2,12,36,150]` | \((n-1)(n-2)^2\) |
| `(0,1,5)` | `(1,)` | 2 | `[0,2,6,12,30]` | \((n-1)(n-2)\) |
| `(0,2,5)` | `(1,)` | 2 | `[1,4,9,16,36]` | \((n-1)^2\) |

Suma: \((n-1)(n-2)^2+(n-1)(n-2)+(n-1)^2=(n-1)^3=[t^2]Z_J(B)\).

**M\(_{69}\)** (testigo \(t^3\), `seed=777`, índice 69; \(\det=4\), SNF\(_p=[0,0,0,0,0,2]\)):

| \(Z\) | \(k\) | \(N_F(2,3,4,5,7)\) |
|---|---:|---|
| `(0,1,2,3,4,5)` | 1 | `[1,2,3,4,6]` |
| `(0,1,2,3,5)` | 2 | `[0,2,6,12,30]` |

En \(n=3\): \(2+2=4\) modos \(t^3\); en general \(2\cdot\frac{(n-1)(n-2)}{1}+2\cdot(n-1)\) modos parciales, con grado \(2\) en la segunda familia.

---

## 3. Corrección del criterio de levantamiento (Bockstein)

### 3.1 Proposición correcta

Sea \(M\in M_d(\mathbb Z)\) con \(\operatorname{rank}_{\mathbb Q}M=d\) y \(\operatorname{rank}_{\mathbb F_2}M=d-1\) (nulidad mód 2 igual a 1). Sea \(b\in\mathbb F_2^d\setminus\{0\}\) con \(b^TM\equiv0\pmod2\), sea \(w=b^TM/2\in\mathbb Z^d\) un levantado entero, y sea \(r\in\mathbb F_2^d\setminus\{0\}\) el kernel derecho: \(Mr\equiv0\pmod2\). Entonces el único factor invariante par de \(M\) tiene valoración
\[
v_2\ge2 \iff w\cdot r\equiv0\pmod2 \iff w\in\operatorname{rowspace}_{\mathbb F_2}(M)
\]
(y \(v_2=1\iff w\cdot r\equiv1\pmod2\)).

**Prueba.** Un levantado \(y=b+2z\) satisface \(y^TM\equiv0\pmod4\) sii
\[
2w+2z^TM\equiv0\pmod4\iff w+z^TM\equiv0\pmod2.
\]
Existe \(z\) sii \(w\) está en el espacio de filas de \(M\bmod2\), que es el ortogonal del kernel derecho \(r\); es decir, sii \(w\cdot r=0\). Por la forma de Smith, la existencia de un levantado a \(\mathbb Z/4\) equivale a \(v_2\ge2\). \(\square\)

### 3.2 Discrepancia con Corte 25

Corte 25 escribió, para \(M_{69}\),
\(b=[1,0,1,1,0,0]\), \(w=(0,1,1,1,1,1)\), y afirmó \(b\cdot w\equiv1\pmod2\). El cálculo directo da
\[
b\cdot w=0\cdot1+0\cdot1+1\cdot1+1\cdot1=2\equiv0\pmod2.
\]
Además el vector que aparece en la obstrucción es \(r\), no \(b\): \(r=[1,1,0,1,0,0]\) y \(w\cdot r=2\equiv0\), en acuerdo con \(v_2=2\). La afirmación de Corte 25 queda corregida.

### 3.3 Tabla de control

| matriz | SNF\(_p\) (valores \(2\)-ádicos) | \(v_2^{\max}\) | \(b\cdot w\bmod2\) | \(w\cdot r\bmod2\) |
|---|---|---:|---:|---:|
| \(M_{69}\) | `[0,0,0,0,0,2]` | 2 | 0 | 0 |
| \(T_B\) (\(3\times3\)) | `[0,0,1]` | 1 | 1 | 1 |
| \(K_5\) | `[0,0,0,0,2]` | 2 | 0 | 0 |

Muestra aleatoria con semilla fija (rango pleno, nulidad \(\mathbb F_2=1\)):

| \(d\) | casos con \(w\cdot r=1\Rightarrow v_2=1\) | casos con \(w\cdot r=0\Rightarrow v_2\ge2\) |
|---:|---:|---:|
| 4 | 79 | 0 |
| 5 | 140 | 2 |
| 6 | 249 | 21 |

Cero excepciones en 491 casos. (En \(d=4\) no hubo casos \(w\cdot r=0\) en la muestra.)

---

## 4. Búsqueda constructiva del falsador de `H_VALUACION`

### 4.1 Qué se busca exactamente

Si `H_VALUACION` falla en \(n=3,p=2\), entonces existen \(A,B\) con \(R_M(A)=R_M(B)\), \(V_2(A)=V_2(B)\) y \(Z_J(A)\ne Z_J(B)\). Como el grado máximo observado es 3, escribir
\[
Z_J(B)-Z_J(A)=\delta_1t+\delta_2t^2+\delta_3t^3.
\]
La igualdad de \(R_M\) da \(\delta_1+\delta_2+\delta_3=0\); la igualdad de \(V_2\) da \(\delta_1+2\delta_2+3\delta_3=0\). Resolviendo:
\[
(\delta_1,\delta_2,\delta_3)=k\,(1,-2,1).
\]
Por tanto el falsador mínimo debe producir exactamente el patrón \((k,-2k,k)\) en \(\{t^1,t^2,t^3\}\).

### 4.2 El átomo sí existe en \(5\times5\)

\[
K_5=\begin{pmatrix}0&1&1&1&1\\1&0&1&1&1\\1&1&0&1&1\\1&1&1&0&1\\1&1&1&1&0\end{pmatrix},
\qquad
W_5=\begin{pmatrix}1&0&1&0&1\\1&0&0&1&1\\1&1&1&1&0\\1&1&0&0&0\\0&1&1&0&1\end{pmatrix}.
\]
Ambas tienen \(\det=4\), pero:
\[
\operatorname{SNF}_p(K_5)=[0,0,0,0,2],\qquad
\operatorname{SNF}_p(W_5)=[0,0,0,1,1].
\]
Con \(s=1\), los exponentes son \(4t^1+t^3\) vs \(3t^1+2t^2\), de modo que
\[
\Delta(t^1,t^2,t^3)=(-1,+2,-1)=-(1,-2,1).
\]
Así, el átomo de falsación existe localmente; la dificultad es empotrarlo en dos matrices con **el mismo \(R_M\) global** y el mismo conteo de celdas.

### 4.3 Sondeos realizados (resultados negativos)

Todos los datos están en `salida_corte26.txt` y `recibo_corte26.json`.

1. **Extensiones de \(K_5\) en \(6\times6\).** Se fija \(K_5\) en el bloque \(5\times5\) superior izquierdo y se varían la fila/columna colgantes:
   - modo base (6 bits, 64 matrices): 11 grupos de huella \((R(2),R(3))\), 0 grupos con \(Z_J\) distinto, 0 pares con mismo \(V\).
   - sonda exploratoria completa (11 bits, 2048 matrices): 86 huellas, 37666 pares; 0 pares con \(Z_J\) distinto dentro de cada huella.
2. **Vecino a distancia 2 de \(M_{69}\).** Girando \((0,1)\) y \((4,2)\):
   \[
   R(2):305=305,\quad R(3):4500=4500,\quad R(4):27061\ne27053.
   \]
   \(Z_J\) cambia con \(\delta=(18,-18,0)\) y \(V\) cambia \(4566\to4548\). No es falsador (cae en \(R(4)\) y en \(V\)).
3. **Padding simétrico de \((A,B)\) a \(8\times8\).** De las \(2^{13}\) máscaras de fila/columna nuevas, solo 4 conservan simultáneamente \(R(2)\) y \(R(3)\): máscaras `0, 55, 140, 2120`. Ninguna produce \(t^3\), y en todas \(V(A_{\rm pad})\ne V(B_{\rm pad})\):
   - `0`: \(V=13176\) vs \(13188\)
   - `55`: \(14752\) vs \(14728\)
   - `140`: \(15328\) vs \(15364\)
   - `2120`: \(15026\) vs \(15008\)
4. **Bloque \(11\times11\): \(\operatorname{diag}(A,K_5)\) vs \(\operatorname{diag}(B,K_5)\).** En \(n=2\) coinciden \(R\) y \(Z_J\), pero en \(n=3\) aparecen diferencias de masa y perfil \(\delta=(+5184,+972,0)\); no conserva \(R_M\). (Sonda exploratoria; no forma parte del script base.)
5. **Duplicaciones/cone de filas y columnas.** Ninguna de las duplicaciones probadas conserva \(R(2)\) y \(R(3)\). (Sonda exploratoria.)

### 4.4 Veredicto

En ninguno de los caminos constructivos ensayados aparece un par con \(R_M\) igual, \(V_2\) igual y \(Z_J\) distinto: **`H_VALUACION` no queda falsada**. Lo que sí queda cerrado y sellado es el mecanismo cuantitativo (lema de celda), la corrección del criterio de Bockstein, y el átomo local \(W_5/K_5\) que muestra exactamente qué forma tendría un falsador futuro.

---

## 5. Caminos abiertos (concretos)

1. **Empotrar el átomo \(K_5/W_5\) con \(R_M\) igual.** Buscar en \(m=6,7\) pares cuyas familias activas incluyan \(K_5\) y \(W_5\) con el mismo \(N_F(n)\), o demostrar que la igualdad de \(R_M\) obliga a \(V\) distinto para todo empotramiento.
2. **Generalizar el lema (c).** Escribir el coeficiente \([t^e]Z_J\) completo para todo \(e\) como suma sobre familias \(F\) y factores invariantes de \(M_F\), y clasificar el grado y el período efectivo por familia.
3. **Búsqueda guiada en \(7\times7\) con restricciones de masa y \(V\).** En lugar de barrer matrices, imponer \(R_M\) y \(V_2\) como restricciones y buscar la familia activa con \(W_5\) y \(K_5\).

---

## 6. Reproducción y archivos

```sh
cd archivo-frio/nota_torsion_resonante_corte26
python3.12 -B torsion_resonante_corte26.py        # 2.88 s, ALL_CHECKS_PASSED
python3.12 -B -m unittest test_torsion_resonante_corte26.py -v
python3.12 -B torsion_resonante_corte26.py --full # extensión K5 de 11 bits (lento)
```

Archivos:

- `torsion_resonante_corte26.py` — script principal;
- `test_torsion_resonante_corte26.py` — pruebas unitarias;
- `salida_corte26.txt` — salida completa;
- `recibo_corte26.json` — recibo estructurado (`schema: CORTE26/1`);
- `lib/torsion_resonante_corte23.py` — copia byte-idéntica de la librería;
- `ORIGEN_CORTE26.txt` — contexto, hashes y comandos;
- `MANIFEST.sha256` — sellado de todos los archivos.

No se modificaron Corte 23, Corte 24 ni Corte 25. Sin git, sin commit, sin push.
