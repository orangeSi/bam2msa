# Vendored tui.cr

Source: https://github.com/threez/tui.cr
Version: v0.5.2 (commit 3e58c74c0be661b27e20c9f9d0efc356d8357b8b)
License: MIT (see upstream shard.yml)

Local patch: removed the optional `require "big"`/BigDecimal dependency from
`validation.cr` so the TUI links without libgmp development symbols.
