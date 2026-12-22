# `torsion-resonante-corte23` v1.0.0 — Corte 23

## Publicado / cerrado

- **Fórmula exacta de \(R_M(n)\)** por Möbius sobre rangos de submatrices de
  \(A=[M\mid\mathbf 1]\) y conteos por SNF; cuasipolinomio de grado \(\le m\),
  periodo divisor del lcm de los factores invariantes. 15/15 validaciones
  directas y cuasipolinomios verificados \(n=1..360\).
- **Teorema de familia \(K_m\)** con fórmula cerrada para \(R_{K_m}(n)\);
  14/14 casos directos.
- **Gemelos universales:** `K4/rep96` y `K5/SPARSE` iguales en 41/41 pares
  (s=1, \(p\le17\), \(n\le8\), \(p\nmid n\)) con masa \(=R_M(n)\), y 11/11 en
  s=2,3 (incluye \(n=8,p=13,17\)).
- **DP exacto de \(K_m\):** 8/8 contra `matroid_predict`; casos nuevos
  `K11 p=2,n=3`, `K13 p=3,n=2`, `K13 p=2,n=3` con masas exactas.
- **Jerarquía exacta:** 11 órbitas `det=4` → 4 clases por \(R_M\) completa;
  \(Z_J\) constante dentro de clase en 13 pares; gemelos nuevos no isomorfos
  `A4/B4`, `A5/B5` con igual \(R_M\) y \(Z_J\) pero distinta distribución SNF.
- **Función generatriz racional** \(N_M(t)/(1-t^L)^{m+1}\) verificada
  \(n=1..60\) en 5 casos; numeradores \(N_M(t)\) en `recibo_corte23.json`.
- **Puente \(\beta_{\mathrm{sop}}\):** transverso a \(R_M\) (`K4` 8 vs
  `rep96` 5 con igual \(R_M\); `orb0`/`orb1` ambos 7 con distinta \(R_M\)).

## Abierto (no reclamado como cerrado)

- **Conjetura:** \(R_M\text{ completa}\Rightarrow Z_J\) (0 contraejemplos en
  el universo probado, sin prueba general).
- Universalidad de gemelos y de gemelos nuevos fuera de la rejilla probada.
- Determinación de estratos SNF por modo (no determinados por \(R_M\)).
- Comparación \(9\times9\) `det=8` y extensión de la fórmula a \(m=6\).

## Verificación

- `corte23/MANIFEST.sha256`: 6/6 archivos originales OK.
- `MANIFEST.sha256`: edición pública OK.
- `python3.12 -B verificar_paquete.py` → `PAQUETE_OK` (7 tests unittest).
- Licencia dual: código y tests GPL-3.0-or-later (`LICENSE`); nota, recibo,
  numeradores \(N_M(t)\), salidas y manifiestos CC BY 4.0
  (`LICENSE-CC-BY-4.0.txt`).
- Zenodo: `10.5281/zenodo.25540905` — https://zenodo.org/records/25540905
  (DOI de concepto: `10.5281/zenodo.25540904`).
