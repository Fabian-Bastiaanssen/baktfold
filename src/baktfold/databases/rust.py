import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys


def get_binary(project_dir: Path) -> Path:
  sys_name = platform.system().lower()
  mach = platform.machine().lower()
  arch = (
      "x86_64"
      if mach in ("x86_64", "amd64")
      else "aarch64" if mach in ("aarch64", "arm64") else mach
  )
  ext = ".exe" if sys_name == "windows" else ""
  os_tag = (
      "linux"
      if sys_name == "linux"
      else "macos" if sys_name == "darwin" else sys_name
  )
  bin_path = project_dir / "bin" / f"uniprot_dat2jsonl-{os_tag}-{arch}{ext}"
  if not bin_path.exists():
    bin_path.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["cargo", "build", "--release"], cwd=project_dir, check=True, shell=True)
    built = project_dir / f"uniprot_dat2jsonl{ext}"
    shutil.copy2(built, bin_path)
  return bin_path
