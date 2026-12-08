# Installation

Choose one method below, then check the [Requirements](#requirements).

## skills CLI

```bash
npx skills add t-0hmura/small-molecule-mechanism
```

Update:

```bash
npx skills update
```

## GitHub CLI

```bash
gh skill install t-0hmura/small-molecule-mechanism small-molecule-mechanism
```

Update:

```bash
gh skill update
```

## Claude Code plugin

```bash
claude plugin marketplace add t-0hmura/small-molecule-mechanism
claude plugin install small-molecule-mechanism@t-0hmura
```

Update:

```bash
claude plugin marketplace update t-0hmura
claude plugin update small-molecule-mechanism@t-0hmura
```

## Codex plugin

```bash
codex plugin marketplace add t-0hmura/small-molecule-mechanism
codex plugin add small-molecule-mechanism@t-0hmura
```

Update:

```bash
codex plugin marketplace upgrade t-0hmura
codex plugin add small-molecule-mechanism@t-0hmura
```

## Antigravity plugin

```bash
agy plugin install https://github.com/t-0hmura/small-molecule-mechanism
```

Update: Re-run the same command.

## Manual clone

```bash
git clone https://github.com/t-0hmura/small-molecule-mechanism ~/small-molecule-mechanism
mkdir -p ~/.claude/skills && ln -s ~/small-molecule-mechanism/skills/small-molecule-mechanism ~/.claude/skills/small-molecule-mechanism                  # Claude Code
mkdir -p ~/.agents/skills && ln -s ~/small-molecule-mechanism/skills/small-molecule-mechanism ~/.agents/skills/small-molecule-mechanism                  # Codex
mkdir -p ~/.gemini/config/skills && ln -s ~/small-molecule-mechanism/skills/small-molecule-mechanism ~/.gemini/config/skills/small-molecule-mechanism    # Antigravity
```

Update:

```bash
git -C ~/small-molecule-mechanism pull
```

## Requirements

The bundled scripts need Python 3.9 or later and use only the standard library. The calculations need the programs below; the skill was checked with the versions in parentheses.

- DFT: ORCA 6 (6.1.1) or Gaussian 16 (C.02), or pdb2reaction with its DFT backend
- Conformer search: CREST (3.0.2) and xtb (6.7.1)
- MLIP: [pdb2reaction](https://t-0hmura.github.io/pdb2reaction/installation.html)
