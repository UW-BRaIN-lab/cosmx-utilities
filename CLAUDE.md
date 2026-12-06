# cosmx-utilities

## Use Serena for Python code

This repo runs the Serena MCP server (`.mcp.json`, with ty as its language server, installed by
`mise install`). Use it for Python code, following Serena's own rules:

- **Start every session or subagent the same way.** Load Serena's tools with ToolSearch, since
  they are deferred. Call `mcp__serena__initial_instructions`, then work through
  `mcp__serena__serena_repl`.
- **Read code with Serena.** Use `s.lsp.get_symbols_overview` and `s.lsp.find_symbol`
  (`include_body=True`) for symbols, `s.lsp.find_referencing_symbols` for callers, and
  `s.fs.read_file` for line ranges.
- **Edit code with Serena.** Use `s.edit.replace_symbol_body`, `s.edit.replace_content`,
  `s.edit.insert_after_symbol` and `s.lsp.rename_symbol`. Create new files with
  `s.fs.create_text_file`.
- **The built-in Read and Edit tools are denied for `*.py`** in `.claude/settings.json`.
- **Don't route around the deny.** Don't use `cat`, `sed`, `head` or `awk` on `.py` files.
- **Searching for discovery is fine.** Grep and Glob are allowed, and so is
  `s.fs.search_for_pattern`. Follow up on what you find with Serena, not Read.
- **Non-code files are unrestricted.** That covers Markdown, YAML, TOML, JSON, CSV, R, shell,
  `uv.lock` and git history. Use any tool for those.

Git history is the exception for code too. `git show`, `git log -p` and `git diff` on `.py`
files are fine, because Serena can't see history.

Commit messages follow `.claude/skills/conventional-commits/SKILL.md`.
