# Acta de autoría y prioridad — Corte 23 / Torsión resonante

**Fecha de emisión:** 2026-12-22
**Autor:** Alexis Román (José Alexis Román Martínez)
**ORCID:** <https://orcid.org/0009-0001-9116-075X>
**Correo de registro:** <alexis_romtz@hotmail.com>
**GitHub:** <https://github.com/alexisromtz-lab>
**Repositorio de esta edición:**
<https://github.com/alexisromtz-lab/torsion-resonante-corte23>  
**DOI Zenodo (v1.0.0):** <https://doi.org/10.5281/zenodo.25540905> (registro
<https://zenodo.org/records/25540905>; concepto `10.5281/zenodo.25540904`)

Este acta deja rastro verificable del trabajo y de sus sellos. No es por sí
misma un DOI ni un depósito público; los sellos permiten comprobar que los
archivos citados existían con ese contenido en esta fecha. Esta edición forma
parte del repositorio público `torsion-resonante-corte23`; ver
`PROVENANCE.md` para la correspondencia con el manifiesto original.

---

## 1. Obra registrada

**Corte 23** de la línea de torsión resonante, sellado en
`archivo-frio/nota_torsion_resonante_corte23/`. Sello SHA-256 original del
`MANIFEST.sha256`:

```
c014b9e6c9f7fef6447fca920a1d2a0056f46ff6b1354ab8817bc2a48523d618
```

Resultados literales de la corrida (`ALL_CHECKS_PASSED`, 38.92 s; 7 tests OK,
3.57 s):

| frente | resultado literal | verificación |
|---|---|---|
| **Fórmula de \(R_M(n)\)** | \(R_M(n)=\sum_{Z\ne\varnothing}\sum_W g_Z(W)(-1)^{|W|}H_n(W,[d]\setminus Z)\), con Möbius de rangos de \(A_{W,Z}\) y \(H_n\) por SNF de \(A_{W,V}\). Cuasipolinomio de grado \(\le m\), periodo divisor del lcm de invariantes. | **15/15** casos directos; cuasipolinomios \(n=1..360\). |
| **Teorema \(K_m\)** | Fórmula cerrada con \(N0_k,X_k,T_k\) y correcciones \(\gcd(k-1,n)\). | **14/14** casos directos (\(m\le9,n\le4\)). |
| **Gemelos universales** | `K4/rep96` y `K5/SPARSE`: igualdad de \(Z_J\) y masa \(=R_M(n)\). | **41/41** con \(s=1\) (\(p\le17,n\le8,p\nmid n\)); **11/11** con \(s=2,3\), incluidos \(n=8,p=13,17\). |
| **DP de \(K_m\)** | DP combinatorio exacto por tipos \((z,a,b)\); validado contra `matroid_predict`. | **8/8**; `K11 p=2,n=3`, `K13 p=3,n=2`, `K13 p=2,n=3` con masa exacta \(=R_{K_m}(n)\). |
| **Jerarquía exacta** | 11 órbitas `det=4` → 4 clases por \(R_M\) completa `[0,10]`, `[1,3,9]`, `[2,5,7]`, `[4,6,8]`; \(Z_J\) idéntico dentro de clase en 13 pares. Gemelos nuevos no isomorfos `A4/B4` (6 vs 11 unos) y `A5/B5` (15 vs 16 unos). | 13 pares × 11 órbitas; 14 pares gemelos incl. \(s=2\); búsqueda aleatoria \(4\times4\) y \(5\times5\) con **0** pares mismo \(R_M\)/distinto \(Z_J\). |
| **Función generatriz y \(\beta\)** | \(G_M(t)=N_M(t)/(1-t^L)^{m+1}\), \(L=3\)/grado 4 (K4) y \(L=4\)/grado 5 (`det4`); \(N_{K4}(t)\) con \(c_2..c_{15}=47,322,1131,2653,4523,5877,5889,4569,2673,1135,305,39,-4,1\); \(\beta_{\mathrm{sop}}=E-V+C\). | Serie racional \(n=1..60\) en 5 casos; \(\beta(K4)=8\) vs \(\beta(rep96)=5\); `orb0`/`orb1` ambos \(\beta=7\) con distinta \(R_M\). |

**Rutas en este repositorio:**
- `corte23/` — script, tests, salida, recibo, nota acumulada, origen y
  manifiesto original (seis archivos sellados).
- `NOTA_CORTE23_AUTOCONTENIDA.md` — nota autocontenida del Corte 23.
- `docs/` — esta acta y `PROVENANCE.md`.

---

## 2. Verificación reproducible

```bash
python3.12 -B verificar_paquete.py
```

Comprueba `corte23/MANIFEST.sha256` (6/6), `MANIFEST.sha256` raíz, los 7 tests
unittest y los valores clave del recibo; debe terminar en `PAQUETE_OK`.

---

## 3. Límites y declaración

- **Conjetura abierta:** la implicación \(R_M\text{ completa}\Rightarrow Z_J\)
  se observa sin contraejemplos en el universo probado, pero **no tiene prueba
  general**; no se reclama como teorema.
- La universalidad de gemelos es empírica y acotada a la rejilla probada
  (\(s\le3\), \(p\le17\), \(n\le8\)).
- Los estratos SNF por modo no quedan determinados por \(R_M\).
- Los seis archivos originales se conservan byte a byte; esta edición pública
  añade sólo nota autocontenida, licencias, cita, metadatos y verificadores.
