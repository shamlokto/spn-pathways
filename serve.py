#!/usr/bin/env python3
"""Local HTTP server for Streptococcus pneumoniae D39 Pathway Studio.

Serves static assets (GitHub Pages-compatible) plus two optional local endpoints:
  - GET  /api/health
  - POST /api/export-pdf     (vector PDF via headless Google Chrome)
  - POST /api/depict-smiles  (on-demand pH 7.4 SVG via RDKit + build_chem_svgs.py)

Zero third-party Python dependencies. Never invokes shell=True.
"""

from __future__ import annotations

import argparse
import json
import mimetypes
import os
import re
import shutil
import subprocess
import sys
import tempfile
from http import HTTPStatus
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlparse

ROOT_DIR = Path(__file__).resolve().parent
DEFAULT_PORT = 8795
MAX_SVG_BYTES = 15 * 1024 * 1024
MAX_JSON_BYTES = 16 * 1024 * 1024
CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome") or "",
    shutil.which("chromium") or "",
]
UV_BIN = "/Users/shamlokto/.local/bin/uv"
CHEM_SCRIPT = ROOT_DIR / "scripts" / "build_chem_svgs.py"
SAFE_ID_RE = re.compile(r"^[A-Za-z0-9_.:-]{1,64}$")

mimetypes.add_type("application/javascript", ".js")
mimetypes.add_type("image/svg+xml", ".svg")
mimetypes.add_type("application/json", ".json")


def find_chrome() -> str | None:
    for candidate in CHROME_CANDIDATES:
        if candidate and Path(candidate).is_file() and os.access(candidate, os.X_OK):
            return candidate
    return None


def find_uv() -> str | None:
    if Path(UV_BIN).is_file() and os.access(UV_BIN, os.X_OK):
        return UV_BIN
    return shutil.which("uv")


class StudioHandler(SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=str(ROOT_DIR), **kwargs)

    def log_message(self, format: str, *args) -> None:  # noqa: A002
        sys.stderr.write(f"[studio] {self.address_string()} - {format % args}\n")

    def _send_json(self, status: int, payload: dict, close: bool = False) -> None:
        raw = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        self.send_header("Cache-Control", "no-store")
        if close:
            self.send_header("Connection", "close")
        self.end_headers()
        self.wfile.write(raw)

    def _read_json_body(self) -> tuple[dict | None, str | None, int]:
        length_hdr = self.headers.get("Content-Length")
        if not length_hdr:
            return None, "Missing Content-Length header.", HTTPStatus.BAD_REQUEST
        try:
            length = int(length_hdr)
        except ValueError:
            return None, "Invalid Content-Length header.", HTTPStatus.BAD_REQUEST
        if length <= 0:
            return None, f"Payload size must be between 1 and {MAX_JSON_BYTES} bytes.", HTTPStatus.BAD_REQUEST
        if length > MAX_JSON_BYTES:
            return None, f"Payload exceeds {MAX_JSON_BYTES} byte limit.", HTTPStatus.REQUEST_ENTITY_TOO_LARGE
        body = self.rfile.read(length)
        try:
            data = json.loads(body.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            return None, f"Invalid JSON body: {exc}", HTTPStatus.BAD_REQUEST
        if not isinstance(data, dict):
            return None, "JSON body must be an object.", HTTPStatus.BAD_REQUEST
        return data, None, HTTPStatus.OK

    def end_headers(self) -> None:
        # Prevent stale JS/JSON during local studio edits
        path = urlparse(self.path).path
        if path.endswith((".js", ".css", ".json", ".html")) or path == "/":
            self.send_header("Cache-Control", "no-cache")
        super().end_headers()

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        if parsed.path == "/api/health":
            self._send_json(
                HTTPStatus.OK,
                {
                    "ok": True,
                    "mode": "local",
                    "pdf": find_chrome() is not None,
                    "rdkit": find_uv() is not None and CHEM_SCRIPT.is_file(),
                },
            )
            return
        if parsed.path.startswith("/api/"):
            self._send_json(HTTPStatus.NOT_FOUND, {"error": "Unknown API endpoint."})
            return
        # Guard against dot-file disclosure and keep directory traversal locked inside ROOT_DIR
        resolved = Path(self.translate_path(parsed.path)).resolve()
        try:
            resolved.relative_to(ROOT_DIR)
        except ValueError:
            self._send_json(HTTPStatus.FORBIDDEN, {"error": "Forbidden path."})
            return
        super().do_GET()

    def do_POST(self) -> None:
        parsed = urlparse(self.path)
        if parsed.path == "/api/export-pdf":
            self._handle_export_pdf()
            return
        if parsed.path == "/api/depict-smiles":
            self._handle_depict_smiles()
            return
        self._send_json(HTTPStatus.NOT_FOUND, {"error": "Unknown API endpoint."})

    def _handle_export_pdf(self) -> None:
        chrome = find_chrome()
        if not chrome:
            self._send_json(
                HTTPStatus.NOT_IMPLEMENTED,
                {"error": "Headless Chrome not found on host. Use browser Print to save PDF."},
            )
            return

        payload, err, err_status = self._read_json_body()
        if err or payload is None:
            self._send_json(err_status, {"error": err or "Invalid request."}, close=(err_status == HTTPStatus.REQUEST_ENTITY_TOO_LARGE))
            return

        svg = payload.get("svg")
        if not isinstance(svg, str):
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": "Field 'svg' must be a string."})
            return
        svg_stripped = svg.lstrip()
        if not (svg_stripped.startswith("<svg") or svg_stripped.startswith("<?xml")):
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": "Field 'svg' must contain valid SVG XML."})
            return
        if len(svg.encode("utf-8")) > MAX_SVG_BYTES:
            self._send_json(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, {"error": "SVG payload exceeds limit."})
            return

        try:
            width = float(payload.get("width", 1100))
            height = float(payload.get("height", 760))
        except (TypeError, ValueError):
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": "Width and height must be numbers."})
            return

        if not (100 <= width <= 6000 and 100 <= height <= 6000):
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": "Canvas dimensions out of supported range."})
            return

        title = str(payload.get("title") or "pathway").strip()
        safe_name = re.sub(r"[^A-Za-z0-9._-]+", "_", title).strip("._-") or "pathway"
        if not safe_name.lower().endswith(".pdf"):
            safe_name += ".pdf"

        # 1 SVG px = 0.75 pt (96 dpi -> 72 pt/in)
        w_pt = round(width * 0.75, 2)
        h_pt = round(height * 0.75, 2)

        html_doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<style>
  @page {{ size: {w_pt}pt {h_pt}pt; margin: 0; }}
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  html, body {{
    width: {w_pt}pt;
    height: {h_pt}pt;
    background: #ffffff;
    overflow: hidden;
  }}
  svg {{
    display: block;
    width: {w_pt}pt;
    height: {h_pt}pt;
  }}
</style>
</head>
<body>
{svg}
</body>
</html>
"""
        with tempfile.TemporaryDirectory(prefix="spn_pdf_") as tmpdir:
            tmp = Path(tmpdir)
            html_path = tmp / "figure.html"
            pdf_path = tmp / "figure.pdf"
            profile_dir = tmp / "chrome_profile"
            profile_dir.mkdir(parents=True, exist_ok=True)
            html_path.write_text(html_doc, encoding="utf-8")

            cmd = [
                chrome,
                "--headless=new",
                "--disable-gpu",
                "--disable-extensions",
                "--no-first-run",
                "--no-sandbox",
                f"--user-data-dir={profile_dir}",
                "--no-pdf-header-footer",
                f"--print-to-pdf={pdf_path}",
                html_path.as_uri(),
            ]
            try:
                proc = subprocess.run(
                    cmd,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    timeout=45,
                    shell=False,
                    check=False,
                )
            except subprocess.TimeoutExpired:
                self._send_json(HTTPStatus.GATEWAY_TIMEOUT, {"error": "PDF export timed out."})
                return
            except OSError as exc:
                self._send_json(HTTPStatus.INTERNAL_SERVER_ERROR, {"error": f"Failed to run Chrome: {exc}"})
                return

            if proc.returncode != 0 or not pdf_path.is_file():
                err_tail = proc.stderr.decode("utf-8", errors="replace").strip()[-400:]
                self._send_json(
                    HTTPStatus.INTERNAL_SERVER_ERROR,
                    {"error": f"Chrome PDF export failed (code {proc.returncode}). {err_tail}"},
                )
                return

            pdf_bytes = pdf_path.read_bytes()
            if not pdf_bytes.startswith(b"%PDF"):
                self._send_json(HTTPStatus.INTERNAL_SERVER_ERROR, {"error": "Generated file is not a valid PDF."})
                return

        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", "application/pdf")
        self.send_header("Content-Disposition", f'attachment; filename="{safe_name}"')
        self.send_header("Content-Length", str(len(pdf_bytes)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(pdf_bytes)

    def _handle_depict_smiles(self) -> None:
        payload, err, err_status = self._read_json_body()
        if err or payload is None:
            self._send_json(err_status, {"error": err or "Invalid request."}, close=(err_status == HTTPStatus.REQUEST_ENTITY_TOO_LARGE))
            return

        smiles = payload.get("smiles")
        if not isinstance(smiles, str):
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": "Field 'smiles' must be a string."})
            return
        smiles = smiles.strip()
        if not smiles or len(smiles) > 500 or any(ord(ch) < 32 for ch in smiles):
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": "SMILES must be 1-500 printable characters."})
            return

        cpd_id = str(payload.get("id") or "CUSTOM").strip()
        if not SAFE_ID_RE.match(cpd_id):
            cpd_id = "CUSTOM"
        name = str(payload.get("name") or cpd_id).strip()[:120]

        uv = find_uv()
        if not uv or not CHEM_SCRIPT.is_file():
            self._send_json(
                HTTPStatus.NOT_IMPLEMENTED,
                {"error": "Local RDKit generator unavailable. Run serve.py with scripts/build_chem_svgs.py."},
            )
            return

        cmd = [
            uv,
            "run",
            "--offline",
            "--with",
            "rdkit",
            "python",
            str(CHEM_SCRIPT),
            "--single-smiles",
            smiles,
            "--id",
            cpd_id,
            "--name",
            name,
        ]
        try:
            proc = subprocess.run(
                cmd,
                cwd=str(ROOT_DIR),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                timeout=30,
                shell=False,
                check=False,
            )
        except subprocess.TimeoutExpired:
            self._send_json(HTTPStatus.GATEWAY_TIMEOUT, {"error": "SMILES depiction timed out."})
            return
        except OSError as exc:
            self._send_json(HTTPStatus.INTERNAL_SERVER_ERROR, {"error": f"Failed to run RDKit tool: {exc}"})
            return

        stdout_text = proc.stdout.decode("utf-8", errors="replace").strip()
        stderr_text = proc.stderr.decode("utf-8", errors="replace").strip()

        # Fallback retry if build_chem_svgs.py accepts only --single-smiles <smiles>
        if proc.returncode != 0 and "unrecognized arguments" in stderr_text:
            cmd_short = [
                uv,
                "run",
                "--offline",
                "--with",
                "rdkit",
                "python",
                str(CHEM_SCRIPT),
                "--single-smiles",
                smiles,
            ]
            proc = subprocess.run(
                cmd_short,
                cwd=str(ROOT_DIR),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                timeout=30,
                shell=False,
                check=False,
            )
            stdout_text = proc.stdout.decode("utf-8", errors="replace").strip()
            stderr_text = proc.stderr.decode("utf-8", errors="replace").strip()

        if proc.returncode != 0:
            err_msg = stderr_text[-300:] or f"SMILES depiction failed (exit {proc.returncode})."
            if err_msg.startswith("{"):
                try:
                    parsed_err = json.loads(err_msg)
                    if isinstance(parsed_err, dict) and parsed_err.get("error"):
                        err_msg = str(parsed_err["error"])
                except json.JSONDecodeError:
                    pass
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": err_msg})
            return

        # Parse JSON object from stdout (handle any leading log lines)
        entry = None
        for candidate in (stdout_text, stdout_text[stdout_text.find("{"):] if "{" in stdout_text else ""):
            if not candidate:
                continue
            try:
                parsed_obj = json.loads(candidate)
                if isinstance(parsed_obj, dict):
                    entry = parsed_obj
                    break
            except json.JSONDecodeError:
                continue

        if not entry or "svg_g" not in entry:
            self._send_json(
                HTTPStatus.INTERNAL_SERVER_ERROR,
                {"error": "Depictor did not return valid SVG entry JSON."},
            )
            return

        entry.setdefault("id", cpd_id)
        entry.setdefault("name", name)
        self._send_json(HTTPStatus.OK, entry)


def main() -> None:
    parser = argparse.ArgumentParser(description="Serve D39 Pathway Studio locally.")
    parser.add_argument("--port", type=int, default=DEFAULT_PORT, help=f"Port to listen on (default: {DEFAULT_PORT})")
    parser.add_argument("--bind", default="127.0.0.1", help="Address to bind (default: 127.0.0.1)")
    args = parser.parse_args()

    if not (1 <= args.port <= 65535):
        parser.error("Port must be between 1 and 65535.")

    server = ThreadingHTTPServer((args.bind, args.port), StudioHandler)
    chrome_ok = find_chrome() is not None
    rdkit_ok = find_uv() is not None and CHEM_SCRIPT.is_file()
    print(f"D39 Pathway Studio serving http://{args.bind}:{args.port}/ (PDF: {'yes' if chrome_ok else 'print fallback'}, RDKit: {'yes' if rdkit_ok else 'off'})", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopping server.")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
