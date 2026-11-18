# RFC NNNN: Title

|                |                                                                |
| -------------- | -------------------------------------------------------------- |
| **RFC**        | NNNN (assigned on acceptance)                                  |
| **Authors**    | Name (affiliation)                                             |
| **Status**     | Draft · Review · Accepted · Rejected · Postponed · Implemented |
| **Type**       | Schema · Kernel semantics · GIQL · Process                     |
| **Created**    | YYYY-MM-DD                                                     |
| **Discussion** | link to PR / discussion thread                                 |
| **Supersedes** | —                                                              |

<!--
Keep it short. An RFC is needed when a change would make two projects
disagree about what the same query, schema, or operation means
(see GOVERNANCE.md §5). Delete guidance comments before submitting.

Normative text uses the key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY
as described in RFC 2119 / RFC 8174, and only in the Specification section.
-->

## Summary

One paragraph. What is being specified or changed, in plain terms.

## Motivation

State the problem before the solution. What goes wrong today, and for whom?
Concrete examples (two projects that disagree, a query that gives different
answers on different engines) are worth more than general arguments.

## Specification

The normative part. Precise enough that someone could implement it, or write a
conformance test for it, without reading anything else in this document.

For a schema RFC, the contract is the Arrow stream. Specify column names, types,
nullability and the meaning of each field. Leave storage formats (Parquet,
Lance, Vortex) out of scope.

## Rationale and alternatives

Why this design and not another. Every alternative gets a fair hearing,
including **doing nothing**.

## Prior art

How other projects and standards handled the same problem: what they chose, what
worked, and what we do differently. Include projects that are no longer active;
their mistakes are useful too.

## Migration

What happens to existing code and data. Which member projects must change, how
users notice, and whether there is a deprecation window.

## Conformance

How an implementation shows it complies: test fixtures, expected outputs, and
the edge cases they cover.

## What would make this a mistake

The evidence or circumstances that would tell us this RFC was the wrong call.

## Unresolved questions

What must be settled during Review, and what can be left to follow-up RFCs.

## Future possibilities

Natural extensions that are explicitly out of scope here.
