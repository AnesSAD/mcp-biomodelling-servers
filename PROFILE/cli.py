"""Commands for the user, outside the agent's tools (spec 12, WB-5).

Accepting a rule is the user's decision, so there is no tool for it. Until the workbench
has a window to do it in, ``mcp-profile-server accept`` does: it shows each rule and asks.
This is a guard against accidents, not a security boundary: whoever can run commands can
pass ``--yes``.
"""
from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from .services.rules import accept_rules, describe_rule, load_rules
from .services.workspace import RULES_FILE


def accept_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="mcp-profile-server accept",
        description="Accept interpretation rules proposed in a PROFILE workspace, so that they can run.",
    )
    parser.add_argument("--workspace", required=True, type=Path, help="The workspace folder (holds rules.yaml).")
    parser.add_argument("--yes", action="store_true", help="Accept without asking.")
    parser.add_argument("rule_ids", nargs="+", metavar="RULE_ID", help="The rules to accept.")
    args = parser.parse_args(argv)

    rules_file = args.workspace / RULES_FILE
    if not rules_file.is_file():
        print(f"error: there is no {RULES_FILE} in {args.workspace}.", file=sys.stderr)
        return 1
    try:
        by_id = {rule.id: rule for rule in load_rules(rules_file)}
        unknown = [rule_id for rule_id in args.rule_ids if rule_id not in by_id]
        if unknown:
            raise ValueError(f"There is no rule {unknown[0]!r} in {rules_file} (rules: {', '.join(by_id)}).")
        for rule_id in args.rule_ids:
            rule = by_id[rule_id]
            print(describe_rule(rule))
            if rule.request:
                print(f"    asked: {rule.request}")
        if not args.yes and input("Accept the rule(s) above? [y/N] ").strip().lower() not in ("y", "yes"):
            print("Nothing accepted.")
            return 1
        accept_rules(rules_file, args.rule_ids)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    print(f"Accepted: {', '.join(args.rule_ids)}.")
    return 0
