# Renders favicon.svg with a Chromium browser (Edge, Chrome) and writes the bitmap favicons that
# pkgdown links to. Needs Pillow (13.0.0 was used). Run from the root of the repository, after logo.R:
#   python Code/Logo/favicons.py path/to/msedge
import pathlib, subprocess, sys, tempfile
from PIL import Image

folder = pathlib.Path("EcoPhyloSim/pkgdown/favicon").resolve()
with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
    page, shot = pathlib.Path(tmp, "page.html"), pathlib.Path(tmp, "shot.png")
    page.write_text(f'<body style="margin:0"><img src="{(folder / "favicon.svg").as_uri()}" '
                    'style="display:block;margin:auto;height:720px">')
    subprocess.run([sys.argv[1], "--headless=new", "--disable-gpu", "--hide-scrollbars", f"--user-data-dir={tmp}/profile",
                    "--default-background-color=00000000", "--window-size=720,720", f"--screenshot={shot}", page.as_uri()],
                   check=True, capture_output=True)
    icon = Image.open(shot).convert("RGBA")
    icon.load()

icon.resize((96, 96), Image.LANCZOS).save(folder / "favicon-96x96.png", optimize=True)
filled = Image.new("RGBA", icon.size, "#2F2A57")   # iOS does not support transparent icons
filled.alpha_composite(icon)
filled.convert("RGB").resize((180, 180), Image.LANCZOS).save(folder / "apple-touch-icon.png", optimize=True)
icon.save(folder / "favicon.ico", sizes=[(16, 16), (32, 32), (48, 48)])
