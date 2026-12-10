# PipeCraft2 <img src='src/assets/PipeCraft2_logo.png' align="right" height="180" />

PipeCraft2 is a user-friendly GUI software for metabarcoding data analysis. It provides:
- Ready-to-run pipelines for common metabarcoding workflows
- Individual analysis modules for custom workflows
- Integration with popular bioinformatics tools

## Quick Start

### For Users

📥 [Download Latest Release (v1.1.0)](https://github.com/pipecraft2/pipecraft/releases/tag/v1.1.0)

📚 [User Guide](https://pipecraft2-manual.readthedocs.io/en/latest/)

### System requirements

PipeCraft2 runs on Electron 45, which sets the minimum operating system versions:

| OS | Minimum |
|---|---|
| Windows | Windows 10 or newer (64-bit) |
| macOS | macOS 13 (Ventura) or newer, Intel or Apple Silicon |
| Linux | A recent 64-bit distribution (tested on Debian 13; older distributions may lack the glibc and GTK that Chromium 156 needs) |

You also need Docker or Podman installed. Older systems (Windows 7/8/8.1, macOS 12 and earlier) can keep using PipeCraft2 1.3.x or older.

### For Developers

Building needs Node.js 22.12 or newer (no C++ compiler is needed).

```
yarn install --frozen-lockfile
yarn dev               # Vite dev server + Electron with hot reload
yarn build             # bundle main, preload and renderer into bundle/
yarn electron:build    # package installers for this OS into electron-out/
```
