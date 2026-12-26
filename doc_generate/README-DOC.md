# README

## Setup the code and environment

Install *miniconda* or a similar tool (e.g. *Anaconda*) and create a conda
environment for the book::

```{bash}
conda env create -f doxygen-doc-env.yml
```

- [miniconda](https://docs.conda.io/en/latest/miniconda.html)
- [Anaconda](https://www.anaconda.com/products/individual)

Activate the conda environment::

```{bash}
conda activate doxygen-doc
```

## Quick way: rake

From the repository root:

```{bash}
rake doc          # build the site in doc_generate/build/html
rake doc_install  # build it and copy it into ../docs (published site)
rake doc_clean    # remove the generated files in doc_generate/
```

`rake doc` runs `make html` inside the conda environment `doxygen-doc`
(through `conda run`; set `DOC_CONDA_ENV` to use another one), or directly
if the environment is already active, and prints the number of Doxygen
warnings. `rake doc_install` replaces the content of `../docs`, keeping
`.nojekyll`.

## Build and view the website

To build the website run::

```{bash}
make html
```

This runs, in order: `doxygen` on `Doxyfile_custom` (C++ headers in
`../include`, sources in `../src`, mainpage `tutorial.md`) and on
`Doxyfile_custom2` (MATLAB classes in `../toolbox/lib`, filtered by
`m2cpp.pl`), `filter.rb`, `doxysphinx` and `sphinx-build`. Doxygen warnings
(e.g. undocumented members) are written to `doxygen_warnings.log` and
`doxygen2_warnings.log`; both should be empty.

The Sphinx theme is `pydata-sphinx-theme` (light/dark switch, top navbar,
search). doxysphinx scopes the Doxygen CSS under `.doxygen-content`, which
disables Doxygen's own dark mode: `_static/doxygen-dark.css` re-declares the
dark colors of `doxygen.css`/`doxygen-awesome.css` for the theme's dark mode
(regenerate it if Doxygen or doxygen-awesome change their variables).
`matlab_mainpage.md` is the Doxygen main page of the MATLAB reference and
`python.md` documents the pybind11 module `G2lib`.
doxygen 1.18 crashes randomly with parallel threads.

When complete, the website is then viewable in your browser::

```
<yourbrowser> build/html/index.html
```

The published site is the tracked folder `../docs` (GitHub pages); update it
with the new build, keeping `.nojekyll`::

```{bash}
rsync -a --delete --exclude .nojekyll build/html/ ../docs/
```

## remove conda env

```{bash}
conda deactivate
conda remove --name doxygen-doc --all
```
