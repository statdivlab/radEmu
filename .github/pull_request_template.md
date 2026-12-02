<!--
Thanks for contributing to radEmu! Please read CONTRIBUTING.md before opening a pull request:
https://github.com/statdivlab/radEmu/blob/main/.github/CONTRIBUTING.md

Scale the detail to the change. A typo fix needs a sentence; a change that affects numerical results needs the full "Changes that affect results" section below. Delete sections that don't apply.
-->

## Linked issue

<!-- e.g., "Closes #123". Not needed for trivial changes (typos, broken links, small doc clarifications). -->

## Type of change

- [ ] Trivial documentation fix (typo, broken link, small clarification)
- [ ] Bug fix
- [ ] New feature
- [ ] Change that affects numerical results (estimates, test statistics, p-values, ...)
- [ ] Change to default behavior
- [ ] Refactoring or performance (no change in results)
- [ ] Other: <!-- describe -->

## What this changes and why

<!-- In your own words. -->

## Checklist

- [ ] I opened an issue and a maintainer responded before I opened this pull request (or the change is trivial).
- [ ] For bug fixes and behavior changes: I added a test that fails without this change and passes with it.
- [ ] For user-visible changes: I added a NEWS.md entry under the development version heading.
- [ ] If I changed roxygen comments, I ran `devtools::document()` and did not edit `man/` by hand.
- [ ] `devtools::check()` passes with no new errors, warnings, or notes.

## Changes that affect results

<!-- Required if this changes estimates, test statistics, p-values, or other numerical results. Delete this section otherwise. -->

### What goes wrong

<!-- Under what settings, and what the user sees. -->

### The cause

<!-- Why the code does the wrong thing: what it actually computes, and what it should compute instead. -->

### Code walkthrough

<!--
Permalinks to the lines that matter: where the problem comes from, how it reaches the user, and where this change fixes it.
To get a permalink on GitHub, press `y` on a file page, or choose "Copy permalink" from the menu next to a selected line.
-->

### Evidence

<!--
Before/after output on a reproducible example (a small table is often clearest), including results under default settings.
Compare against an independent reference: an alternative algorithm in the package, a closed-form result, or a simulation.
"The tests pass" is not, on its own, evidence that a statistical change is correct.
-->

### Scope

<!-- What else could this affect? Does default behavior change? -->

## Use of AI tools

- [ ] I did not use AI tools for this contribution.
- [ ] I used AI tools for this contribution (describe below).

<!-- If you used AI tools: which ones, and for what (e.g., drafting code, writing tests, writing this description)? -->

- [ ] I understand every change in this pull request, can explain it, and have run the code myself.
