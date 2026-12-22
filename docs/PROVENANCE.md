# Procedencia y edición pública

## 1. Sello original del archivo local

Los archivos fuente del Corte 23 se cerraron y sellaron localmente el
2026-12-21 en `archivo-frio/nota_torsion_resonante_corte23/`. Hash SHA-256 de
aquel `MANIFEST.sha256` original:

```
c014b9e6c9f7fef6447fca920a1d2a0056f46ff6b1354ab8817bc2a48523d618  MANIFEST.sha256
```

Hashes SHA-256 de los seis archivos sellados, copiados **byte a byte** a
`corte23/` sin modificación:

| archivo | SHA-256 |
|---|---|
| `torsion_resonante_corte23.py` | `c23c8269afd3248a2d0df4c86eb4f5b82b8e16e20b93e1cbf86d49fa419d9319` |
| `test_torsion_resonante_corte23.py` | `77ec1f35886631c02000b7367fef9fadf635e617d22e533303ac877a7f1ca117` |
| `salida_corte23.txt` | `d7ce53fd09a3a6e8e0948b65b73c7e5b750ad60b663c973e628374ed4b073f97` |
| `recibo_corte23.json` | `73e87f239639105fb9a27d5d1b48702f9a2de8718d09b703a310c4d5e863d92d` |
| `NOTA_TORSION_RIGIDEZ_Y_APLICACIONES.md` | `db12dbb189acf450d9b195b3f54deaac4b857094d3f4a8bf7e48869222777eb4` |
| `ORIGEN_CORTE23.txt` | `b7d04b2fef00685434aa560e59d02c511a9bddc4c8106cf2122b735bf459ef42` |

El prefijo de `NOTA_TORSION_RIGIDEZ_Y_APLICACIONES.md` (sin la sección 33)
coincide byte a byte con la nota de Corte 22
(`sha256 93a13b53a6858bfa4247cfbd9d8096e4428787fd3a4e0cec8f86464113eae9a8`);
la sección 33 se añadió al final. Los manifiestos de Corte 19–22 permanecen
intactos.

## 2. Cambios de la edición pública

1. **Archivos sellados intactos:** los seis archivos de `corte23/` se copiaron
   sin cambios; `corte23/MANIFEST.sha256` verifica 6/6.
2. **Añadidos de publicación:**
   - `NOTA_CORTE23_AUTOCONTENIDA.md` (nota autocontenida derivada de la
     sección 33 y de `recibo_corte23.json`, sin alterar los datos),
   - `README.md`, `LICENSES.md`, `LICENSE`, `LICENSE-CC-BY-4.0.txt`,
     `CITATION.cff`, `.zenodo.json`, `zenodo.md`,
     `RELEASE_NOTES_v1.0.0.md`,
   - `verificar_paquete.py`, `depositar_zenodo.py`,
   - `docs/ACTA_PRIORIDAD_20261222.md`, `docs/PROVENANCE.md`, `.gitignore`.
3. **Sellos públicos:** se generó `MANIFEST.sha256` en la raíz para la edición
   pública; el manifiesto original de `corte23/` no se modificó.
4. **Sin cambios de resultados:** no se reejecutó el script sobre los archivos
   sellados ni se editaron `salida_corte23.txt` o `recibo_corte23.json`.

## 3. Reparto de licencias

- **Código y tests** (`corte23/torsion_resonante_corte23.py`,
  `corte23/test_torsion_resonante_corte23.py`, `verificar_paquete.py`,
  `depositar_zenodo.py`): **GPL-3.0-or-later** (`LICENSE`).
- **Nota, recibo, numeradores \(N_M(t)\), salidas y manifiestos**: **CC BY 4.0**
  (`LICENSE-CC-BY-4.0.txt`).
- Atribución: José Alexis Román Martínez (ORCID 0009-0001-9116-075X),
  Platino Labs, `torsion-resonante-corte23` v1.0.0.

## 4. Verificación

```bash
python3.12 -B verificar_paquete.py
```

Verifica `corte23/MANIFEST.sha256`, `MANIFEST.sha256`, los 7 tests unittest
y los valores clave del recibo; debe terminar en `PAQUETE_OK`.
