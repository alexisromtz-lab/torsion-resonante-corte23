# Torsión resonante — Corte 23 · v1.0.0

Nota autocontenida y paquete reproducible del **Corte 23** de la línea de
torsión resonante: fórmula exacta de \(R_M(n)\), universalidad extendida de
gemelos, DP exacto de \(K_m\), jerarquía por \(R_M\) con gemelos nuevos,
función generatriz racional y puente con el defecto \(\beta\).

**Autor:** José Alexis Román Martínez (Alexis Román) ·
**ORCID:** [0009-0001-9116-075X](https://orcid.org/0009-0001-9116-075X) ·
**Afiliación:** Platino Labs  
**Licencia:** código y tests GPL-3.0-or-later; nota, recibo, numeradores
\(N_M(t)\), salidas y manifiestos CC BY 4.0 (ver `LICENSES.md`).  
**Repositorio:** <https://github.com/alexisromtz-lab/torsion-resonante-corte23>  
**DOI Zenodo (v1.0.0):** [10.5281/zenodo.25540905](https://doi.org/10.5281/zenodo.25540905) · **DOI de concepto:** [10.5281/zenodo.25540904](https://doi.org/10.5281/zenodo.25540904) · **Registro:** <https://zenodo.org/records/25540905>

## Resultados publicados

| frente | resultado | verificación |
|---|---|---|
| **Fórmula exacta de \(R_M(n)\)** | \(R_M(n)=\sum_{Z}\sum_W g_Z(W)(-1)^{|W|}H_n(W,[d]\setminus Z)\) por Möbius y SNF de submatrices de \(A=[M\mid\mathbf 1]\); cuasipolinomio de grado \(\le m\) y periodo divisor del lcm de invariantes. | 15/15 casos directos; cuasipolinomios verificados \(n=1..360\). |
| **Teorema de familia \(K_m\)** | fórmula cerrada para \(R_{K_m}(n)\) con correcciones \(\gcd(k-1,n)\). | 14/14 casos directos (\(m\le9,n\le4\)). |
| **Gemelos universales** | `K4/rep96` y `K5/SPARSE`: igualdad de \(Z_J\) y masa \(=R_M(n)\). | **41/41** con \(s=1\) (\(p\le17,n\le8,p\nmid n\)); **11/11** con \(s=2,3\) (incluye \(n=8,p=13,17\)). |
| **DP combinatorio de \(K_m\)** | DP exacto por tipos \((z,a,b)\) validado contra `matroid_predict`. | 8/8; cierres `K11 p=2,n=3`, `K13 p=3,n=2`, `K13 p=2,n=3` con masa exacta \(=R_{K_m}(n)\). |
| **Jerarquía exacta** | 11 órbitas `det=4` → 4 clases por \(R_M\) completa; \(Z_J\) idéntico dentro de clase en 13 pares; gemelos nuevos no isomorfos `A4/B4` y `A5/B5`. | 13 pares × 11 órbitas; 14 pares gemelos; 0 contraejemplos en búsqueda aleatoria \(4\times4\) y \(5\times5\). |
| **Función generatriz y \(\beta\)** | \(G_M(t)=N_M(t)/(1-t^L)^{m+1}\); numeradores \(N_M(t)\) en el recibo; \(\beta_{\mathrm{sop}}=E-V+C\) transverso a \(R_M\). | Serie racional verificada \(n=1..60\) en 5 casos; `K4` \(\beta=8\) vs `rep96` \(\beta=5\); `orb0`/`orb1` \(\beta=7\) con distinta \(R_M\). |

## Conjetura abierta (no reclamada como teorema)

**La implicación \(R_M\text{ completa}\Rightarrow Z_J\)** se observa sin
contraejemplos en todo el universo probado (búsqueda aleatoria \(4\times4\) y
\(5\times5\), 11 órbitas y gemelos), pero **no tiene prueba general**. La
universalidad de los gemelos es también conjetura empírica acotada a la
rejilla probada. Los estratos SNF por modo no quedan determinados por
\(R_M\) (los gemelos nuevos tienen distribuciones SNF distintas con igual
\(R_M\) y \(Z_J\)).

## Contenido

```
NOTA_CORTE23_AUTOCONTENIDA.md   nota/paper autocontenida del Corte 23 (CC BY 4.0)
corte23/                        archivos sellados del Corte 23
  torsion_resonante_corte23.py        script reproducible (GPL-3.0-or-later)
  test_torsion_resonante_corte23.py   tests unittest (GPL-3.0-or-later)
  salida_corte23.txt                  salida ALL_CHECKS_PASSED
  recibo_corte23.json                 recibo + numeradores N_M(t)
  NOTA_TORSION_RIGIDEZ_Y_APLICACIONES.md  nota acumulada (sección 33)
  ORIGEN_CORTE23.txt                  origen y veredictos
  MANIFEST.sha256                     sello original de estos seis archivos
LICENSE                         GPLv3 (texto completo, código)
LICENSE-CC-BY-4.0.txt           CC BY 4.0 (texto legal, nota/datos)
LICENSES.md                     reparto exacto por archivo
CITATION.cff                    metadatos de cita
.zenodo.json                    metadatos de depósito Zenodo
zenodo.md                       borrador y campos del registro Zenodo
RELEASE_NOTES_v1.0.0.md         notas de la etiqueta v1.0.0
verificar_paquete.py            verificador de sellos, tests y recibo
depositar_zenodo.py             despacho de depósito (ensayo por defecto)
docs/PROVENANCE.md              procedencia y edición pública
docs/ACTA_PRIORIDAD_20261222.md acta de autoría y prioridad
MANIFEST.sha256                 sello de la edición pública
```

## Verificación rápida

Requisitos: Python 3.12+, `shasum`. Sin dependencias externas.

```bash
python3.12 -B verificar_paquete.py
```

Comprueba los dos manifiestos, ejecuta los 7 tests unittest y valida los
valores clave del recibo; debe terminar en `PAQUETE_OK`.

Reproducción completa del Corte 23 (opcional; ~39 s):

```bash
cd corte23
shasum -a 256 -c MANIFEST.sha256
PYTHONDONTWRITEBYTECODE=1 python3.12 -B torsion_resonante_corte23.py
PYTHONDONTWRITEBYTECODE=1 python3.12 -B -m unittest -v test_torsion_resonante_corte23.py
```

Esperado: `ALL_CHECKS_PASSED` y `Ran 7 tests ... OK`.

## Cita

Ver `CITATION.cff`. Si se usa este paquete, citar la release `v1.0.0` del
repositorio y el DOI de Zenodo `10.5281/zenodo.25540905`
(<https://doi.org/10.5281/zenodo.25540905>; concepto `10.5281/zenodo.25540904`).

## Procedencia y edición pública

La edición pública conserva byte a byte los seis archivos sellados del Corte
23 y añade la nota autocontenida, licencias, cita, metadatos y verificadores.
El detalle y los hashes originales están en `docs/PROVENANCE.md`.
