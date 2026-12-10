# Installation

Choose one method below, then check the [Requirements](#requirements).

## skills CLI

```bash
npx skills add t-0hmura/mol-reaction-mechanism
```

Update:

```bash
npx skills update
```

## GitHub CLI

```bash
gh skill install t-0hmura/mol-reaction-mechanism mol-reaction-mechanism
```

Update:

```bash
gh skill update
```

## Claude Code plugin

```bash
claude plugin marketplace add t-0hmura/mol-reaction-mechanism
claude plugin install mol-reaction-mechanism@t-0hmura
```

Update:

```bash
claude plugin marketplace update t-0hmura
claude plugin update mol-reaction-mechanism@t-0hmura
```

## Codex plugin

```bash
codex plugin marketplace add t-0hmura/mol-reaction-mechanism
codex plugin add mol-reaction-mechanism@t-0hmura
```

Update:

```bash
codex plugin marketplace upgrade t-0hmura
codex plugin add mol-reaction-mechanism@t-0hmura
```

## Antigravity plugin

```bash
agy plugin install https://github.com/t-0hmura/mol-reaction-mechanism
```

Update: Re-run the same command.

## Manual clone

```bash
git clone https://github.com/t-0hmura/mol-reaction-mechanism ~/mol-reaction-mechanism
mkdir -p ~/.claude/skills && ln -s ~/mol-reaction-mechanism/skills/mol-reaction-mechanism ~/.claude/skills/mol-reaction-mechanism                  # Claude Code
mkdir -p ~/.agents/skills && ln -s ~/mol-reaction-mechanism/skills/mol-reaction-mechanism ~/.agents/skills/mol-reaction-mechanism                  # Codex
mkdir -p ~/.gemini/config/skills && ln -s ~/mol-reaction-mechanism/skills/mol-reaction-mechanism ~/.gemini/config/skills/mol-reaction-mechanism    # Antigravity
```

Update:

```bash
git -C ~/mol-reaction-mechanism pull
```

## Requirements

The bundled scripts need Python 3.9 or later and use only the standard library. The calculations need the programs below; the skill was checked with the versions in parentheses.

- DFT: ORCA 6 (6.1.1) or Gaussian 16 (C.02), or pdb2reaction with its DFT backend
- Conformer search: CREST (3.0.2) and xtb (6.7.1)
- MLIP: [pdb2reaction](https://t-0hmura.github.io/pdb2reaction/installation.html)
