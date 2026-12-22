# Zenodo — `torsion-resonante-corte23` v1.0.0

## Registro

- **Título:** Corte 23 — Torsión resonante: fórmula exacta de R_M(n), gemelos universales, DP de K_m y función generatriz racional
- **Autor:** José Alexis Román Martínez (`Román Martínez, José Alexis`)
- **ORCID:** `0009-0001-9116-075X`
- **Correo:** `alexis_romtz@hotmail.com`
- **Afiliación:** Platino Labs
- **Tipo:** Preprint / nota autocontenida + paquete reproducible (código y datos)
- **Versión:** v1.0.0
- **Idioma:** Español (`spa`)
- **Fecha:** 2026-12-22
- **Licencia del registro:** CC BY 4.0 para la nota, el recibo, los numeradores
  \(N_M(t)\), las salidas y los manifiestos; el código y los tests se
  distribuyen bajo **GPLv3 (GPL-3.0-or-later)**. Ver `LICENSES.md`.
- **DOI (versión v1.0.0):** `10.5281/zenodo.25540905` — https://doi.org/10.5281/zenodo.25540905
- **DOI de concepto:** `10.5281/zenodo.25540904` — https://doi.org/10.5281/zenodo.25540904
- **Registro Zenodo:** https://zenodo.org/records/25540905
- **Repositorio:** <https://github.com/alexisromtz-lab/torsion-resonante-corte23>
  (tag `v1.0.0`)

## Abstract

Nota autocontenida y paquete reproducible del Corte 23 de la línea de torsión
resonante.

- **Fórmula exacta de \(R_M(n)\):** \(R_M(n)=\sum_{\varnothing\ne Z}\sum_W
  g_Z(W)(-1)^{|W|}H_n(W,[d]\setminus Z)\), con Möbius sobre rangos de
  submatrices de \(A=[M\mid\mathbf 1]\) y conteos por SNF. Es un
  cuasipolinomio de grado \(\le m\) con periodo divisor del lcm de los factores
  invariantes. Validada en 15 casos directos; el teorema de familia \(K_m\)
  da una fórmula cerrada validada en 14 casos.
- **Gemelos universales:** `K4/rep96` y `K5/SPARSE` iguales en 41/41 pares con
  \(s=1\) (\(p\in\{2,3,5,7,11,13,17\}\), \(n\in\{2,\dots,8\}\), \(p\nmid n\)) y
  masa \(=R_M(n)\) en 41/41; 11/11 en \(s=2,3\) (incluye \(n=8\), \(p=13,17\)).
- **DP exacto de \(K_m\):** DP combinatorio por tipos \((z,a,b)\) validado 8/8
  contra `matroid_predict`; casos nuevos `K11 p=2,n=3`, `K13 p=3,n=2`,
  `K13 p=2,n=3` con masas exactas \(=R_{K_m}(n)\).
- **Jerarquía exacta y gemelos nuevos:** 11 órbitas `det=4` → 4 clases por
  \(R_M\) completa; \(Z_J\) idéntico dentro de clase en 13 pares; pares no
  isomorfos `A4/B4` y `A5/B5` con igual \(R_M\) y \(Z_J\) pero distinta
  distribución SNF por modo; 0 contraejemplos con mismo \(R_M\) y distinto
  \(Z_J\) en búsqueda aleatoria \(4\times4\) y \(5\times5\).
- **Función generatriz racional y \(\beta\):**
  \(G_M(t)=N_M(t)/(1-t^L)^{m+1}\), verificada para \(n=1,\dots,60\) en cinco
  casos; numeradores \(N_M(t)\) en el recibo; \(\beta_{\mathrm{sop}}=E-V+C\)
  transverso a \(R_M\) (`K4` \(\beta=8\) vs `rep96` \(\beta=5\) con igual
  \(R_M\); `orb0`/`orb1` \(\beta=7\) con distinta \(R_M\)).

## Métodos (resumen)

Aritmética entera exacta (`int`, sin `float`), Python 3.12 `-B` sólo con la
biblioteca estándar. Möbius sobre rangos de submatrices de la matriz de
soportes; SNF exacto para \(H_n(W,K)\); cuasipolinomios canónicos en forma
binomial y numeradores extraídos de los \(\Delta\); DP combinatorio sobre suma
módulo \(n\) para \(K_m\); descomposición de Fourier por modos \(q\) para
\(Z_J\); búsqueda aleatoria con semillas fijas para colisiones de \(R_M\);
sello SHA-256 de los archivos originales y de la edición pública.

## Límites

- **Conjetura abierta:** \(R_M\text{ completa}\Rightarrow Z_J\) no tiene prueba
  general; 0 contraejemplos en el universo probado.
- La universalidad de los gemelos (y de los gemelos nuevos) es empírica y
  acotada a la rejilla probada (\(s\le3\), \(p\le17\), \(n\le8\)).
- Los estratos SNF por modo no están determinados por \(R_M\).
- La comparación \(9\times9\) `det=8` y la extensión de la fórmula a \(m=6\)
  quedan para Corte 24.

## Ficheros para subir

- `torsion-resonante-corte23-v1.0.0.tar.gz` (archivo determinista del tag
  `v1.0.0`)
- `MANIFEST.sha256` (sellos de la edición pública)
- `NOTA_CORTE23_AUTOCONTENIDA.md`
- `README.md`, `LICENSES.md`, `LICENSE`, `LICENSE-CC-BY-4.0.txt`
- `zenodo.md`, `CITATION.cff`, `.zenodo.json`

## Depósito

El despachador `depositar_zenodo.py` es **ensayo por defecto** y sólo publica
con `--ejecutar` y `ZENODO_TOKEN` en el entorno:

```bash
python3.12 depositar_zenodo.py              # ensayo, sin red
ZENODO_TOKEN=... python3.12 depositar_zenodo.py --ejecutar
```

Metadatos JSON completos: `.zenodo.json`.

**Estado:** publicado en Zenodo el 2026-12-22 (registro `25540905`; DOI de
versión `10.5281/zenodo.25540905`, concepto `10.5281/zenodo.25540904`).
Archivos del registro: `torsion-resonante-corte23-v1.0.0.tar.gz` y
`SHA256SUMS_PUBLICACION.txt`.
