# Sums of distinct powers after finite deletion

**Will Howe, Grant Huffman, Jensen Kohlmeyer and Liam Kruer**

Research manuscript · 12 December 2026 · 86 pages

[Read the paper](paper/Powers.pdf) · [Source](paper/Powers.tex) · [Problem and companion results](Scope.md) · [Authorship](AUTHORS.md)

This manuscript presents a proposed proof of the positive-cutoff case of [Erdős problem 124](https://www.erdosproblems.com/124). For a finite set of distinct bases at least three, suppose their gcd is one and the reciprocal sum $\sum_{d\in D}1/(d-1)$ is at least one. After any fixed finite deletion of labelled powers, the proposed result gives representations of all sufficiently large integers. A label consists of a base and an exponent. Coincident values from different bases may be used separately.

Theorem 1 is on page 1. Sections 2–12 treat the general Fourier estimate. The cases involving the triples $\{3,4,6\}$ and $\{3,4,7\}$ use an additional signed estimate in Sections 13–15 and 22–26. Sections 16–21 establish the properties of the limiting densities. Section 27 concludes the proof on page 84. Appendix A gives the finite transfer bounds on page 85. References, acknowledgments and author addresses appear on page 86.

The paper is a proposed solution for mathematical review. It has no independent referee report or prize decision.

## Reproduction

From the repository root, with Tectonic 0.17.0 and its TeX resources installed, run

```sh
mkdir -p build
tectonic --only-cached --keep-logs --outdir build paper/Powers.tex
```

On a new installation, omit `--only-cached` for the first run to fetch missing TeX resources. The bibliography and tables are included in the source. PDF metadata may vary across builds.

The [finite calculations](checks/README.md) are optional aids for reviewing Sections 2 and 14 and Appendix A. They cover only the indicated finite inequalities.

## Project

[Ghuffy1](https://github.com/Ghuffy1) is the designated repository owner and submitting account for [JSP-000131](https://github.com/TheJustinSunPrize/awards/blob/main/problems/catalog-0101-0200.md#JSP-000131). All four authors contributed equally. The manuscript credits assistance from OpenAI's Codex and GPT models.
