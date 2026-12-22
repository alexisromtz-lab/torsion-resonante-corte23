#!/usr/bin/env python3.12
# -*- coding: utf-8 -*-
"""Verifica sellos, tests y valores clave del recibo del Corte 23."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CORTE = ROOT / "corte23"


def run(cmd, cwd, env=None):
    print(">", " ".join(cmd), "  [cwd=%s]" % cwd)
    p = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, env=env)
    if p.stdout:
        print(p.stdout.rstrip())
    if p.stderr:
        print(p.stderr.rstrip(), file=sys.stderr)
    if p.returncode != 0:
        raise SystemExit("FALLO: %s (rc=%d)" % (" ".join(cmd), p.returncode))
    return p.stdout


def check_recibo():
    doc = json.loads((CORTE / "recibo_corte23.json").read_text(encoding="utf-8"))
    if doc.get("schema") != "CORTE23/1":
        raise SystemExit("FALLO: schema inesperado en el recibo")
    if doc.get("all_checks_passed") is not True:
        raise SystemExit("FALLO: all_checks_passed != true")
    if doc.get("script_sha256") != (
        "c23c8269afd3248a2d0df4c86eb4f5b82b8e16e20b93e1cbf86d49fa419d9319"
    ):
        raise SystemExit("FALLO: script_sha256 inesperado")
    v = doc["veredictos"]
    fr = v["FORMULA_RM_CUASIPOLINOMIO"]
    if fr["validacion_directa"] != 15 or not fr["todos_ok"]:
        raise SystemExit("FALLO: validacion directa de R_M")
    if fr["K_m_formula_validada"] != 14 or not fr["K_m_todos_ok"]:
        raise SystemExit("FALLO: validacion de la formula K_m")
    cuasi = fr["cuasipolinomios"]
    esperados = {
        "K4": [47, 322, 1131, 2888, 6133],
        "clase A": [105, 1172, 5405, 17264, 43989],
        "clase B": [119, 1240, 5677, 17912, 45295],
        "clase C": [122, 1244, 5680, 17904, 45258],
        "clase D": [125, 1268, 5761, 18096, 45633],
    }
    for k, exp in esperados.items():
        if cuasi[k]["R_2_6"] != exp:
            raise SystemExit("FALLO: cuasipolinomio %s" % k)
    if cuasi["K4"]["L"] != 3 or cuasi["K4"]["grado"] != 4:
        raise SystemExit("FALLO: periodo/grado K4")
    for k in ("clase A", "clase B", "clase C", "clase D"):
        if cuasi[k]["L"] != 4 or cuasi[k]["grado"] != 5:
            raise SystemExit("FALLO: periodo/grado %s" % k)
    gu = v["GEMELOS_UNIVERSALIDAD"]
    for det in ("det3", "det4"):
        r = gu["rejilla_s1"][det]
        if r["pares"] != 41 or r["iguales"] != 41 or r["masa_ok"] != 41:
            raise SystemExit("FALLO: rejilla s=1 %s" % det)
        if r["mismatches"]:
            raise SystemExit("FALLO: mismatches s=1 %s" % det)
    for key in ("det3_s2", "det3_s3", "det4_s2", "det4_s3"):
        r = gu["s2_s3"][key]
        if r["iguales"] != 11 or r["total"] != 11 or r["mismatches"]:
            raise SystemExit("FALLO: s=2,3 %s" % key)
    if gu["contraejemplos"] != 0:
        raise SystemExit("FALLO: contraejemplos de gemelos")
    if gu["n8_p13_s3_det4"] != {"0": 1376256, "3": 190009}:
        raise SystemExit("FALLO: Z_J(det4, n=8, p=13, s=3)")
    km = v["KM_DP"]
    if km["dp_validaciones"] != 8 or not km["dp_todos_ok"]:
        raise SystemExit("FALLO: DP de K_m")
    t = km["targets"]
    if t["K11 p2 n3"]["Z_J"] != {
        "0": 4251528, "1": 1590226, "2": 332, "3": 924, "4": 110,
    }:
        raise SystemExit("FALLO: Z_J(K11 p2 n3)")
    if t["K11 p2 n3"]["masa"] != 1591592 or t["K11 p2 n3"]["R_formula"] != 1591592:
        raise SystemExit("FALLO: masa K11 p2 n3")
    if t["K13 p3 n2"]["Z_J"] != {"0": 114688, "1": 59708, "2": 1717}:
        raise SystemExit("FALLO: Z_J(K13 p3 n2)")
    if t["K13 p3 n2"]["masa"] != 61425:
        raise SystemExit("FALLO: masa K13 p3 n2")
    if t["K13 p2 n3"]["Z_J"] != {
        "0": 44641044, "1": 16457556, "2": 3588, "3": 2576,
    }:
        raise SystemExit("FALLO: Z_J(K13 p2 n3)")
    if t["K13 p2 n3"]["masa"] != 16463720:
        raise SystemExit("FALLO: masa K13 p2 n3")
    j = v["JERARQUIA_EXACTA"]
    if j["clases_RM_11_orbits"] != [[0, 10], [1, 3, 9], [2, 5, 7], [4, 6, 8]]:
        raise SystemExit("FALLO: clases R_M de las 11 orbitas")
    if j["within_class_Z_diffs"]:
        raise SystemExit("FALLO: diferencias dentro de clase")
    if j["mismo_R_distinto_Z_encontrados"] != 0:
        raise SystemExit("FALLO: mismo R_M distinto Z_J")
    g = v["FUNCION_GENERATRIZ_BETA"]
    if g["N_K4"] != {
        "2": 47, "3": 322, "4": 1131, "5": 2653, "6": 4523, "7": 5877,
        "8": 5889, "9": 4569, "10": 2673, "11": 1135, "12": 305, "13": 39,
        "14": -4, "15": 1,
    }:
        raise SystemExit("FALLO: numerador N_K4(t)")
    if g["beta_K4"] != 8 or g["beta_rep96"] != 5:
        raise SystemExit("FALLO: beta K4/rep96")
    if g["beta_orb0"] != 7 or g["beta_orb1"] != 7:
        raise SystemExit("FALLO: beta orb0/orb1")
    print("RECIBO_OK")


def main():
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if not (ROOT / "MANIFEST.sha256").exists():
        raise SystemExit("FALLO: falta MANIFEST.sha256 raiz")
    run(["shasum", "-a", "256", "-c", "MANIFEST.sha256"], CORTE)
    run(["shasum", "-a", "256", "-c", "MANIFEST.sha256"], ROOT)
    run([sys.executable, "-B", "-m", "unittest",
         "test_torsion_resonante_corte23.py", "-v"], CORTE, env)
    check_recibo()
    # Los tests no deben alterar los sellos.
    run(["shasum", "-a", "256", "-c", "MANIFEST.sha256"], CORTE)
    run(["shasum", "-a", "256", "-c", "MANIFEST.sha256"], ROOT)
    print("PAQUETE_OK")


if __name__ == "__main__":
    main()
