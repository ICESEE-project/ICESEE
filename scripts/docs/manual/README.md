# Build the ICESEE user manual

Run `python3 scripts/docs/manual/build.py` from the repository root with Pandoc 3.9 and a full TeX Live 2026 installation on the search path. The script uses LuaLaTeX and the Libertinus, Fira Sans and Inconsolata fonts from TeX Live. Python uses only its standard library. No numerical model is imported.

The command replaces [the manual](../../../docs/handbook/ICESEE-user-manual.pdf) after three passes. Supply `--work` followed by an empty directory outside the checkout to keep the TeX files, cross-references and log. The document date is fixed for this edition in the page layout and build environment. Update both for a new edition.

Edit the chapters in [the handbook](../../../docs/handbook/README.md). Their reading order is recorded in `CHAPTERS`. The two generated reference indexes remain online. The chapter diagrams use the node text and directed edges of the four mode diagrams. Insert figures as standalone Markdown images. If an identically named PDF accompanies a PNG, the manual uses that PDF at text width to preserve vector detail. Regenerate both versions when revising a plot.

Before publishing, run `python3 scripts/docs/check_links.py`, then inspect the cover, contents, chapter starts, repeated table headers, diagrams, equations and plots in the PDF. Check links to the online source against the branch in `SITE` and confirm the publication date.
