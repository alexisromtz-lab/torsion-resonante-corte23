#!/usr/bin/env python3.12
"""Verificador unificado del paquete torsion_resonante v2.0.0 (Cortes 23–26)."""
from __future__ import annotations

import hashlib
import json
import re
import sys
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def parse_manifest(path: Path):
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        digest, rel = line.split(None, 1)
        out.append((digest, rel.strip()))
    return out


def verify_manifest(base: Path, manifest: Path) -> bool:
    ok = True
    for digest, rel in parse_manifest(manifest):
        p = base / rel
        if not p.exists():
            print("FALTA", p)
            ok = False
        elif sha(p) != digest:
            print("SHA MISMATCH", p)
            ok = False
    return ok


def count_pdf_pages(pdf: Path) -> int:
    b = pdf.read_bytes()
    text = b
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", b, re.S):
        try:
            text += zlib.decompress(m.group(1))
        except Exception:
            pass
    return len(re.findall(rb"/Type\s*/Page\b", text))


def main() -> int:
    ok = True

    # 1. Manifiestos internos de los cortes
    for sub in ("corte23", "corte24", "corte26"):
        base = ROOT / "cortes" / sub
        man = base / "MANIFEST.sha256"
        if not man.exists():
            print("FALTA MANIFIESTO INTERNO", man)
            ok = False
        else:
            ok &= verify_manifest(base, man)

    # 2. Manifiesto del paquete
    bundle_manifest = ROOT / "MANIFEST.sha256"
    if not bundle_manifest.exists():
        print("FALTA MANIFEST.sha256 del paquete")
        return 1
    ok &= verify_manifest(ROOT, bundle_manifest)

    # 3. Archivos obligatorios
    required = [
        "README.md",
        "ERRATA.md",
        "LICENSE",
        "LICENSE-CODE",
        "LICENSE-TEXTS",
        "CITATION.cff",
        ".zenodo.json",
        "ORIGEN_PAQUETE_V2.0.0.txt",
        "verificar_paquete.py",
        "cortes/corte23/torsion_resonante_corte23.py",
        "cortes/corte23/NOTA_TORSION_RIGIDEZ_Y_APLICACIONES.md",
        "cortes/corte23/test_torsion_resonante_corte23.py",
        "cortes/corte23/recibo_corte23.json",
        "cortes/corte23/salida_corte23.txt",
        "cortes/corte24/torsion_resonante_corte24.py",
        "cortes/corte24/lib/torsion_resonante_corte23.py",
        "cortes/corte24/NOTA_TORSION_RIGIDEZ_Y_APLICACIONES.md",
        "cortes/corte24/test_torsion_resonante_corte24.py",
        "cortes/corte24/recibo_corte24.json",
        "cortes/corte24/salida_corte24.txt",
        "cortes/corte25_autopsia/autopsia_AB_corte25.py",
        "cortes/corte25_autopsia/NOTA_EXPLORATORIA_CORTE25.md",
        "cortes/corte26/torsion_resonante_corte26.py",
        "cortes/corte26/lib/torsion_resonante_corte23.py",
        "cortes/corte26/NOTA_CORTE26.md",
        "cortes/corte26/test_torsion_resonante_corte26.py",
        "cortes/corte26/recibo_corte26.json",
        "cortes/corte26/salida_corte26.txt",
        "nota/torsion_resonante_cortes23-26.tex",
        "nota/torsion_resonante_cortes23-26.pdf",
        "correspondencia/borrador_correo_tecnico.txt",
    ]
    for rel in required:
        if not (ROOT / rel).exists():
            print("FALTA", rel)
            ok = False

    # 4. Recibos y coherencia de librería
    for rel in ("cortes/corte23/recibo_corte23.json",
                "cortes/corte24/recibo_corte24.json",
                "cortes/corte26/recibo_corte26.json"):
        rec = json.loads((ROOT / rel).read_text(encoding="utf-8"))
        if rec.get("all_checks_passed") is not True:
            print("RECIBO NO OK", rel)
            ok = False
        if not str(rec.get("schema", "")).startswith("CORTE"):
            print("SCHEMA INESPERADO", rel)
            ok = False

    libs = [
        ROOT / "cortes" / "corte23" / "torsion_resonante_corte23.py",
        ROOT / "cortes" / "corte24" / "lib" / "torsion_resonante_corte23.py",
        ROOT / "cortes" / "corte26" / "lib" / "torsion_resonante_corte23.py",
    ]
    if len({sha(p) for p in libs}) != 1:
        print("LIBRERIA CORTE 23 DISTINTA ENTRE COPIAS")
        ok = False

    # 5. Errata y licencia
    errata = (ROOT / "ERRATA.md").read_text(encoding="utf-8").lower()
    readme = (ROOT / "README.md").read_text(encoding="utf-8").lower()
    for needle in ("retractad", "kernel derecho", "491", "0 excepciones", "rowspace"):
        if needle not in errata:
            print("ERRATA SIN", needle)
            ok = False
    for needle in ("retractad", "kernel derecho", "491", "v2.0.0", "cortes 23–26", "10.5281/zenodo.25540904"):
        if needle not in readme:
            print("README SIN", needle)
            ok = False
    for needle in ("v2.0.0", "10.5281/zenodo.25540904", "corte 23"):
        if needle not in errata:
            print("ERRATA SIN", needle)
            ok = False

    meta = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    if meta.get("version") != "2.0.0":
        print("ZENODO VERSION INESPERADA", meta.get("version"))
        ok = False
    if not any(c.get("orcid") == "0009-0001-9116-075X" for c in meta.get("creators", [])):
        print("ZENODO SIN ORCID")
        ok = False
    if "10.5281/zenodo.25540904" not in meta.get("notes", ""):
        print("ZENODO SIN DOI DE CONCEPTO")
        ok = False
    cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    for needle in ("version: 2.0.0", "0009-0001-9116-075X", "10.5281/zenodo.25540904"):
        if needle not in cff:
            print("CITATION SIN", needle)
            ok = False

    lic = (ROOT / "LICENSE").read_text(encoding="utf-8")
    for needle in ("GPL-3.0-or-later", "CC-BY-4.0"):
        if needle not in lic:
            print("LICENSE SIN", needle)
            ok = False

    # 6. PDF de 6 a 8 páginas con cabecera %PDF
    pdf = ROOT / "nota" / "torsion_resonante_cortes23-26.pdf"
    if pdf.exists():
        if not pdf.read_bytes().startswith(b"%PDF"):
            print("PDF INVALIDO")
            ok = False
        else:
            pages = count_pdf_pages(pdf)
            print("PDF paginas:", pages)
            if not (6 <= pages <= 8):
                print("PDF FUERA DE RANGO 6-8 PAGINAS")
                ok = False

    print("PAQUETE_OK" if ok else "PAQUETE_FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
