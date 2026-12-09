# Bioconda recipe

`meta.yaml` and `build.sh` build KrakenClip from the GitHub tarball of a
release tag, for linux-64, linux-aarch64, osx-64 and osx-arm64. The Python
bindings are not part of this package.

## Submitting it (first time)

Bioconda packages live in
[bioconda/bioconda-recipes](https://github.com/bioconda/bioconda-recipes);
a recipe is added by pull request
([contributor guide](https://bioconda.github.io/contributor/index.html)).

1. Push the `vX.Y.Z` tag, so that the release workflow publishes the release.
2. Put the version and the tarball's checksum in `meta.yaml` (already done
   for 0.3.0):

   ```bash
   curl -sL https://github.com/hecrp/KrakenClip/archive/refs/tags/v0.3.0.tar.gz | sha256sum
   ```

3. Fork `bioconda/bioconda-recipes`, copy `meta.yaml` and `build.sh` to
   `recipes/krakenclip/`, and open a pull request. Its CI builds and tests the
   package on every platform; a Bioconda member reviews and merges it.

   ```bash
   cp packaging/bioconda/meta.yaml packaging/bioconda/build.sh ../bioconda-recipes/recipes/krakenclip/
   ```

To try the build locally first, with `bioconda-utils` installed:

```bash
bioconda-utils build recipes config.yml --packages krakenclip
```

## New releases

Once the package exists, the Bioconda bot notices new GitHub release tags and
opens the version-bump pull request itself; it only needs approving. Update
this copy when the build changes (dependencies, build script), and bump
`build: number` for a rebuild of the same version.
