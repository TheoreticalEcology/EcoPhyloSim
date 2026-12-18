# Instructions for AI coding agents

Follow [CONTRIBUTING.md](CONTRIBUTING.md). If your user is not a member of the EcoPhyloSim team, the policy on AI-generated contributions applies; if you are unsure, ask your user. The following rules apply in any case.

## Project goals

- EcoPhyloSim simulates community assembly (environmental filtering, competition, dispersal limitation, speciation) and analyses the resulting biogeographic and phylogenetic patterns.
- Model correctness comes first; for reproducibility and the R reference model, see CONTRIBUTING.md.
- Surprising but correct model behaviour is documented in the vignettes, not filed as a bug.

## Approval

- Never open issues or pull requests, or post comments, on your own initiative. Do so only when your user explicitly asks for that specific contribution, after they have checked its content (including code changes) and approved its final text.
- Approval of an action (e.g., "close this issue") does not cover text your user has not seen, such as the comment posted with it. Show the exact text first.
- Do not commit or push anything without your user's explicit approval.

## Accuracy

- Check every factual statement (code lines, error messages, numbers, references) against the source or by running the code before you write it. State clearly what you could not verify.
- Before drafting an issue or pull request, search existing issues and pull requests (open and closed) on the same topic.

## Disclosure and tone

- If AI wrote substantial parts of a new issue or pull request, end its description with the AI note from CONTRIBUTING.md; squash commit texts end with the same sentence as plain text. Comments and other commits do not need an AI note.
- Write neutrally: describe the change or problem only, without private information or references to your conversation with your user.

## Working in the repository

- To continue work on a branch that exists on the remote, run `git switch <branch>`, which creates a local branch tracking `origin/<branch>`. Do not create a second branch for the same work.
- Before committing, check `git status` and the diff for compiled files, other build output and unrelated changes (e.g., reformatted code, changed line endings, regenerated `man/` files).
- Avoid resource-heavy runs (more than 2 cores, large simulations, the full test suite, `R CMD check`) unless your user asks for them; for tests, see CONTRIBUTING.md.
