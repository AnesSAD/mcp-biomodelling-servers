# NeKo server: specifications

These documents specify new features of the NeKo MCP server: the server
that builds signalling networks from OmniPath, SIGNOR and other databases
through the [NeKo library](https://github.com/sysbio-curie/Neko)
(`nekomata` on PyPI). They change only this repository: the library is
used as it is.

No code is written until a spec is accepted.

## Index

| # | Spec | Status |
|---|---|---|
| 01 | [Model review and curation](01-model-review.md) | Accepted |

## Spec format

Every spec has the same sections:

- **Purpose**: what the spec decides.
- **Background**: what NeKo (the server and the library) does today, with
  file and line references.
- **Proposal**: what the server will do.
- **Decisions**: the decisions already taken, recorded as **Decided (date):
  …**, then the questions still open (**Decisions to make**), each with options
  and a recommended default. A spec is accepted once every question has an
  answer.
- **Out of scope**.

## Review process

1. Settle each open decision. The spec is updated, each decision is recorded
   as **Decided (date): …**, and the status becomes `Accepted`.
2. When a later decision changes an accepted spec, it goes back to
   `In review`.
3. Code follows the accepted spec. If the code and the spec disagree, the spec
   is updated with the user first.
