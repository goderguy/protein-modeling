# Rosetta installation workspace

This directory contains a placeholder layout for the Rosetta molecular modeling
suite. Rosetta downloads are only available to registered users of
[RosettaCommons](https://www.rosettacommons.org/software/license-and-download).
Because the installer requires accepting their academic/commercial license,
the archive cannot be fetched automatically from this environment.

## Directory layout

```
rosetta/
├── README.md               ← this file
├── dist/                   ← optional copies of downloaded release archives
├── install_rosetta.sh      ← helper script to unpack a Rosetta tarball
├── releases/               ← extracted Rosetta releases (one directory per version)
└── current -> releases/... ← convenience symlink to the latest extracted release
```

## Install steps

1. Create a RosettaCommons account and download the official Rosetta archive
   that matches your OS (e.g. `Rosetta_bin_macOS_3.14_bundle.tgz` or
   `Rosetta_bin_linux_3.14_bundle.tgz`).
2. Move the downloaded archive into this folder (placing it inside `dist/` keeps
   things organized but is optional).
3. Run `bash install_rosetta.sh /full/path/to/Rosetta_archive.tgz [release-name]`.
   - The optional `release-name` lets you rename the extracted directory inside
     `releases/` (e.g. pass `3.14` so you get `releases/3.14`).
4. The script extracts the archive, copies it into `dist/` for reference, and
   updates `current` to point at the newly unpacked release.
5. Visit `current/main/source` and build the components you need, for example:

   ```bash
   cd "<workspace>/Protein Modeling/rosetta/current/main/source"
   ./scons.py -j$(sysctl -n hw.physicalcpu 2>/dev/null || nproc) mode=release bin
   ```

   Adjust the build options (`extras=python`, `apps=...`, etc.) according to your
   workflow. The build step can take 30–60 minutes depending on the CPU count.

## Environment tips

- Set `ROSETTA3_DB` to the database directory inside `current/main/database`.
- Add `current/main/source/bin` to your `PATH` to use Rosetta command line apps.
- Keep downloaded archives in `dist/` so you can recreate the installation later.
- `install_rosetta.sh` is idempotent—re-run it with a new archive whenever a
  fresh release is available.
