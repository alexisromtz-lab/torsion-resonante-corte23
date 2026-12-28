# torsion_resonante v2.0.0 — Cortes 23–26

**Fecha:** 2026-12-28  
**Autor:** José Alexis Román Martínez · ORCID [0009-0001-9116-075X](https://orcid.org/0009-0001-9116-075X) · Platino Labs  
**Estado:** versión v2.0.0 publicada en Zenodo (registro `25726539`, DOI `10.5281/zenodo.25726539`) y en GitHub (tag/release `v2.0.0`) como nueva versión de `torsion-resonante` Corte 23 (v1.0.0, registro Zenodo `25540905`) bajo el concepto `10.5281/zenodo.25540904`.  
**Repositorio:** [alexisromtz-lab/torsion-resonante-corte23](https://github.com/alexisromtz-lab/torsion-resonante-corte23) (repo existente de Corte 23, tag `v1.0.0`; no se crea uno nuevo).  
**DOI de versión v2.0.0:** [10.5281/zenodo.25726539](https://doi.org/10.5281/zenodo.25726539). **DOI de concepto:** [10.5281/zenodo.25540904](https://doi.org/10.5281/zenodo.25540904). Esta versión v2.0.0 no reutiliza el DOI de versión `10.5281/zenodo.25540905` (v1.0.0, Corte 23).  
**Licencia dual:** código bajo **GPL-3.0-or-later** (`LICENSE-CODE`); textos, notas, LaTeX/PDF, datos y borradores bajo **CC BY 4.0** (`LICENSE-TEXTS`). Véase `LICENSE`.

**Título técnico:** *Contraejemplo a \(R_M\Rightarrow Z_J\) en \(m=6\), celdas de Fourier y corrección del criterio de levantamiento 2-ádico.*

---

## Relación con v1.0.0 (Corte 23)

Esta versión **v2.0.0** expande el Corte 23 publicado como `torsion-resonante` v1.0.0 (registro Zenodo `25540905`, DOI de versión `10.5281/zenodo.25540905`) a los **Cortes 23–26** e incorpora la **errata vinculante de Corte 25** (bloque siguiente y `ERRATA.md`), además de Corte 24 y Corte 26. Se publica como nueva versión bajo el mismo concepto `10.5281/zenodo.25540904`; no reutiliza el DOI de versión `25540905`.

---

## ERRATA — retractación explícita de Corte 25

Queda **retractada** la afirmación de la nota exploratoria de Corte 25 según la cual, para el testigo \(M_{69}\), se tenía \(b\cdot w\equiv 1\pmod 2\) y que ello abría la capa \(4\)-primaria (véase `cortes/corte25_autopsia/NOTA_EXPLORATORIA_CORTE25.md`). El cálculo directo da \(b\cdot w\equiv 0\pmod 2\) para el testigo \(M_{69}\) citado; además el vector relevante en la obstrucción es el **kernel derecho** de \(M\bmod 2\), no el kernel izquierdo \(b\).

**Criterio correcto** (para \(M\in M_d(\mathbb Z)\), \(\operatorname{rank}_{\mathbb Q}M=d\); sea \(\tilde b\) un levantado de \(b\in\ker(M^T\bmod 2)\) y \(w_b=\tilde b^TM/2\bmod 2\)):

- Si **existe** \(r\in\ker(M\bmod 2)\) con \(w_b\cdot r\equiv 1\pmod 2\), el levantamiento de \(b\) a \(\mathbb Z/4\) está bloqueado: la capa correspondiente se queda en \(v_2=1\).
- Si \(w_b\cdot r\equiv 0\pmod 2\) **para todo** \(r\in\ker(M\bmod 2)\) —equivalente a \(w_b\in\operatorname{rowspace}_{\mathbb F_2}(M)\)— el levantamiento a \(\mathbb Z/4\) existe y la capa \(2\)-ádica alcanza \(v_2\ge2\).

Cuando \(\dim_{\mathbb F_2}\ker(M\bmod 2)=1\), con único \(r\ne0\): \(w\cdot r\equiv 1\pmod 2\iff v_2=1\), y \(w\cdot r\equiv 0\pmod 2\iff v_2\ge2\). Para nulidad \(>1\) vale la formulación con cuantificadores \(\exists r/\forall r\) anterior; el mapa de Bockstein \(b\mapsto(r\mapsto w_b\cdot r)\) codifica todos los factores invariantes a la vez. La errata completa, con prueba y tabla de control (491 casos, 0 excepciones), está en `ERRATA.md`.

---

## Resultados afirmados como verificados

1. **Contraejemplo exacto \((A,B)\) en \(6\times6\)** (Corte 24): \(R_M(A)(n)=R_M(B)(n)\) para todo \(n\), pero \([t^2]Z_J(A)= (n-1)^2\) y \([t^2]Z_J(B)= (n-1)^3\) en \(p=2,s=1\) (en \(n=3\): \(4\) frente a \(8\)). Por tanto \(R_M\) no determina \(Z_J\).
2. **Lema de celda de Fourier** (Corte 26): para una familia de modos \(F=(Z,A)\), con \(W=[d]\setminus Z\), \(I=[m]\setminus A\) y \(B_F\) las filas inactivas restringidas a \(W\), el conteo exacto \(N_F(n)\) es una suma de inclusión-exclusión explícita de grado
   \[
   k_F=|W|-\operatorname{rank}_{\mathbb Q}(B_F|_W)
   \]
   (igualdad en las familias realizadas y medidas). Además
   \[
   [t^2]Z_J(M;2,n,1)=\sum_F c_F N_F(n),\qquad c_F=\#\{\text{factores invariantes de }M_F\text{ con }v_2=1\},
   \]
   lo que unifica \((n-1)^2\) en \(A\) y \((n-1)^3\) en \(B\).
3. **Corrección del criterio de levantamiento** mediante \(r\in\ker(M\bmod 2)\) (Corte 26): \(M_{69}\) tiene \(w\cdot r=2\equiv0\pmod 2\) y \(\operatorname{SNF}_p=[0,0,0,0,0,2]\); muestra aleatoria de 491 casos con nulidad \(\mathbb F_2=1\) y 0 excepciones (79+140+249 bloqueados en \(v_2=1\); 2+21 abren \(v_2\ge2\)).
4. **Átomo local \(K_5\) frente a \(W_5\)** (Corte 26): ambas \(5\times5\) con \(\det=\pm4\), pero \(\operatorname{SNF}_p(K_5)=[0,0,0,0,2]\) y \(\operatorname{SNF}_p(W_5)=[0,0,0,1,1]\), con diferencia en \(\{t^1,t^2,t^3\}\) igual a \(-(1,-2,1)\). El átomo de falsación existe localmente; falta el empotramiento global con igual \(R_M\).

## Estado abierto / retractado

- **Retractado:** \(b\cdot w\equiv 1\pmod2\) y la dirección opuesta del criterio de levantamiento de Corte 25 (corregido arriba; ver `ERRATA.md`).
- **Abierto:** falsar o probar `H_VALUACION` con \(R_M+V_p\) iguales y \(Z_J\) distinto. La obstrucción actual es de empotramiento global en \(R_M\); no se encontró falsador en los sondeos constructivos de Corte 26.
- **Abierto:** la frontera \(9\times9\), \(\det=8\) (Corte 24).

---

## Contenido del paquete

```
torsion_resonante_v2.0.0/
├── README.md
├── ERRATA.md
├── CITATION.cff
├── .zenodo.json
├── LICENSE
├── LICENSE-CODE
├── LICENSE-TEXTS
├── MANIFEST.sha256
├── ORIGEN_PAQUETE_V2.0.0.txt
├── verificar_paquete.py
├── cortes/
│   ├── corte23/            # teorema de R_M, librería base
│   ├── corte24/            # contraejemplo (A,B), DP de Z_J, gemelos, frontera 9x9
│   ├── corte25_autopsia/   # nota exploratoria (contiene la errata retractada)
│   └── corte26/            # lema de celda, corrección kernel derecho, átomo W5/K5
├── nota/
│   ├── torsion_resonante_cortes23-26.tex
│   └── torsion_resonante_cortes23-26.pdf
└── correspondencia/
    └── borrador_correo_tecnico.txt
```

El antiguo `archivo-frio/paquete_cortes_23_24_25.tar.gz` queda **superado y no debe publicarse** por arrastrar la afirmación retractada de Corte 25. La copia `cortes/corte25_autopsia/` se conserva como registro histórico; la lectura vigente es la de este README y `ERRATA.md`.

## Verificación

```sh
cd torsion_resonante_v2.0.0
python3.12 -B verificar_paquete.py
# esperado: PAQUETE_OK
shasum -a 256 -c MANIFEST.sha256
```

Reproducción de Corte 26 incluida:

```sh
cd cortes/corte26
python3.12 -B torsion_resonante_corte26.py
python3.12 -B -m unittest test_torsion_resonante_corte26.py -v
```

Corte 23 y Corte 24 conservan sus propios manifiestos, pruebas y recibos dentro de `cortes/corte23/` y `cortes/corte24/`.

## Citación

```
torsion_resonante v2.0.0 — Cortes 23–26: contraejemplo a R_M ⇒ Z_J,
celdas de Fourier y corrección del criterio de levantamiento 2-ádico.
José Alexis Román Martínez. ORCID: 0009-0001-9116-075X.
DOI de versión: 10.5281/zenodo.25726539.
DOI de concepto: 10.5281/zenodo.25540904.
Licencia dual GPL-3.0-or-later / CC BY 4.0.
```
