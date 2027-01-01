Contributing to vegsoup
=======================

Contributions are welcome, be it a question, a bug report, an idea or code.

Questions and bug reports
-------------------------

Please open an [issue](https://github.com/kardinal-eros/vegsoup/issues). For a
bug, include

- a short example that shows the problem, if possible with one of the data sets
  supplied with the package (`barmstein`, `berchtesgaden`, `windsfeld`),
- what you expected and what happened instead,
- the output of `sessionInfo()`.

Changes to the code
-------------------

For larger changes please open an issue first, so that the idea can be discussed
before you invest time.

1. Fork the repository and create a branch from `master`. The package is in the
   folder `pkg`.
2. Make the change. Update the help page in `pkg/man` if the behaviour of a
   function changes, and add a test to `pkg/tests`.
3. Describe changes that users will notice at the top of `pkg/ChangeLog`.
4. Build and check the package. A Fortran compiler is needed, see
   [README.md](README.md), and LaTeX for the manual and the vignette.

   ```
   R CMD build pkg
   R CMD check vegsoup_*.tar.gz
   ```

5. Open a pull request. The same check runs automatically on Linux, macOS and
   Windows.

If you use code from another source, name its author and license. If generative
AI was used for a contribution, please say so in the pull request.

Maintenance
-----------

vegsoup is maintained by Roland Kaiser, who decides on changes and releases.

License
-------

vegsoup is distributed under the GPL, version 2 or later. By contributing you
agree that your contribution is distributed under the same terms. The full text
of version 2 is in the file [LICENSE](LICENSE), code of other authors is listed in
[COPYRIGHTS](pkg/inst/COPYRIGHTS).
