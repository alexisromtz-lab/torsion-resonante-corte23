# ERRATA — retractación de la afirmación de Corte 25 sobre \(b\cdot w\) y el levantamiento 2-ádico

**Paquete:** `torsion_resonante v2.0.0` (Cortes 23–26; nueva versión de v1.0.0 — Corte 23)
**Fecha:** 2026-12-28
**Autor:** José Alexis Román Martínez · ORCID `0009-0001-9116-075X` · Platino Labs
**Estado:** errata vinculante sobre `cortes/corte25_autopsia/NOTA_EXPLORATORIA_CORTE25.md`.

Esta versión `v2.0.0` expande el Corte 23 publicado (`torsion-resonante` v1.0.0, registro Zenodo `25540905`, DOI `10.5281/zenodo.25540905`) a los **Cortes 23–26** e incorpora esta **errata vinculante de Corte 25**. Se publicó como nueva versión con DOI de versión `10.5281/zenodo.25726539` bajo el mismo concepto `10.5281/zenodo.25540904`; no reutiliza el DOI de versión `25540905`.

## 1. Texto retractado

La nota exploratoria de Corte 25 afirmaba, a propósito del testigo \(M_{69}\):

- que \(b=[1,0,1,1,0,0]\) y \(w=(0,1,1,1,1,1)\) satisfacen \(b\cdot w\equiv 1\pmod 2\);
- que ese hecho «bloquea el segundo levantamiento y abre la capa \(4\)-primaria», identificando \(b\cdot w\equiv1\pmod2\) con \(v_2=2\) y \(t^3\).

**Ambas afirmaciones quedan retractadas.** El cálculo directo con los vectores citados da
\[
b\cdot w = 0\cdot 0 + 0\cdot 1 + 1\cdot 0 + 1\cdot 1 + 0\cdot 1 + 0\cdot 1 = 2 \equiv 0 \pmod 2.
\]
Además, el vector que controla la obstrucción de levantamiento es el **kernel derecho** de \(M\bmod2\) (o, equivalentemente, el espacio de filas módulo 2), no el kernel izquierdo \(b\).

## 2. Criterio correcto

Sea \(M\in M_d(\mathbb Z)\) con \(\operatorname{rank}_{\mathbb Q}M=d\). Sea \(s=\dim_{\mathbb F_2}\ker(M\bmod2)\) la nulidad mód 2 (izquierda = derecha para matrices cuadradas). Para cada \(b\in\ker(M^T\bmod2)\), elija un levantado \(\tilde b\in\mathbb Z^d\) y defina
\[
w_b \;=\; \frac{\tilde b^{T}M}{2}\in\mathbb Z^d
\quad\text{(su clase módulo el espacio de filas de }M\bmod2\text{ está bien definida).}
\]
El mapa de Bockstein es
\[
\beta_M:\ker(M^T\bmod2)\longrightarrow \bigl(\ker(M\bmod2)\bigr)^*,\qquad
\beta_M(b)(r) \;=\; w_b\cdot r \pmod 2.
\]

Entonces:

- **Obstruido en \(v_2=1\):** si existe \(r\in\ker(M\bmod2)\) con \(w_b\cdot r\equiv 1\pmod 2\), entonces \(b\) no se levanta a un vector nulo izquierdo módulo \(4\); la dirección \(2\)-ádica asociada se queda en \(v_2=1\).
- **Levanta a \(v_2\ge2\):** si \(w_b\cdot r\equiv 0\pmod 2\) **para todo** \(r\in\ker(M\bmod2)\) —equivalentemente \(w_b\in\operatorname{rowspace}_{\mathbb F_2}(M)\)— entonces existe un levantado \(y=b+2z\) con \(y^TM\equiv0\pmod4\), y la capa \(2\)-ádica correspondiente alcanza \(v_2\ge2\).

En términos globales, si \(\operatorname{SNF}_p(M)\) tiene factores con valoraciones \(a_i=v_2(d_i)\ge1\),
\[
\dim_{\mathbb F_2}\ker\beta_M=\#\{i:a_i\ge2\},\qquad
\dim_{\mathbb F_2}\operatorname{im}\beta_M=\#\{i:a_i=1\}.
\]
Por tanto, cuando \(s=\dim\ker(M\bmod2)=1\), con único \(r\ne0\):
\[
v_2\ge2 \iff w\cdot r\equiv0\pmod2
\quad\Longleftrightarrow\quad
v_2=1 \iff w\cdot r\equiv1\pmod2.
\]
La dirección es la opuesta a la que se afirmaba en Corte 25.

### Prueba corta

Un levantado \(y=\tilde b+2z\) cumple \(y^TM\equiv0\pmod4\) sii
\[
2w_b+2z^TM\equiv0\pmod4
\quad\Longleftrightarrow\quad
w_b+z^TM\equiv0\pmod2.
\]
Existe \(z\) sii \(w_b\) está en el espacio de filas de \(M\bmod2\). El ortogonal del espacio de filas es \(\ker(M\bmod2)\) (kernel derecho); por tanto la condición es \(w_b\cdot r=0\) para todo \(r\in\ker(M\bmod2)\). Por la forma normal de Smith, la existencia de un levantado a \(\mathbb Z/4\) es equivalente a que el factor invariante correspondiente tenga valoración \(v_2\ge2\).

## 3. Tabla de control (Corte 26)

| matriz | \(\operatorname{SNF}_p\) (valores \(2\)-ádicos) | \(v_2^{\max}\) | \(b\cdot w\bmod2\) | \(w\cdot r\bmod2\) |
|---|---|---:|---:|---:|
| \(M_{69}\) (`seed=777`, índice 69) | `[0,0,0,0,0,2]` | 2 | 0 | 0 |
| \(T_B\) (\(3\times3\)) | `[0,0,1]` | 1 | 1 | 1 |
| \(K_5\) | `[0,0,0,0,2]` | 2 | 0 | 0 |

Para \(M_{69}\): \(b=[1,0,1,1,0,0]\), \(r=[1,1,0,1,0,0]\), \(w=(0,1,1,1,1,1)\), \(b\cdot w=2\equiv0\), \(w\cdot r=2\equiv0\), coherente con \(v_2=2\).
Para \(T_B\): \(b=r=(1,1,1)\), \(w=(1,1,1)\), \(w\cdot r=3\equiv1\), coherente con \(v_2=1\).

Muestra aleatoria con semilla fija, matrices de rango pleno sobre \(\mathbb Q\) y nulidad \(\mathbb F_2=1\):

| \(d\) | \(w\cdot r=1\Rightarrow v_2=1\) | \(w\cdot r=0\Rightarrow v_2\ge2\) | excepciones |
|---:|---:|---:|---:|
| 4 | 79 | 0 | 0 |
| 5 | 140 | 2 | 0 |
| 6 | 249 | 21 | 0 |
| **total** | **468** | **23** | **0** |

Total: **491 casos, 0 excepciones**.

## 4. Consecuencias para el paquete

- `cortes/corte25_autopsia/` se conserva solo como registro histórico de la exploración; su afirmación sobre \(b\cdot w\) no debe citarse como resultado.
- Este paquete `torsion_resonante v2.0.0` integra Corte 26 y sustituye al tarball antiguo `paquete_cortes_23_24_25.tar.gz`, que no debe publicarse.
- El resto de resultados de Corte 25 (familias de modos de \((A,B)\), lectura matroidal, conjetura `H_VALUACION`) se mantiene como material exploratorio, con la salvedad de que `H_VALUACION` sigue abierta.

Verificación reproducible: `python3.12 -B cortes/corte26/torsion_resonante_corte26.py` (sección 2) y `python3.12 -B verificar_paquete.py`.
