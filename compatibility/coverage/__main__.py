"""Look up the measured examples and open checks for each contract row."""

import argparse
import json

from .index import ROLES, read, summarize


def describe(row, index):
    req = row["requirement"]
    print(f"{req['id']}  [{req['target']}, candidate {req['candidate']}]")
    print("  " + row["observation"])
    for role, keys in row["witnesses"].items():
        if not keys:
            print(f"  {role:<12} -")
        for i, key in enumerate(keys):
            doc = index[key]
            numbers = ",".join(map(str, doc["lines"].values()))
            detail = doc["scope"]
            if detail in {"paired", "projected"}:
                detail += f", {doc['different_fields']}/{doc['printed_fields']} fields differ"
            print(f"  {role if not i else '':<12} {key}  [{detail}]  {doc['path']}  L{numbers}")
    print("  Open check   " + row["open_check"])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", choices=("1981", "later", "all"), default="all")
    parser.add_argument("--show", metavar="ID_OR_PREFIX", help="show links and open checks")
    parser.add_argument("--case", metavar="KEY", help="list requirements using a specific witness")
    parser.add_argument(
        "--missing",
        choices=(*ROLES, "links", "paired"),
        help="list requirements lacking this kind of evidence",
    )
    parser.add_argument(
        "--json", action="store_true", help="include variant names and one-based file locations"
    )
    args = parser.parse_args(argv)
    items, index = read()
    if args.case and args.case not in index:
        parser.error("unknown witness key")
    groups = {}
    chosen = []
    for group in ("1981", "later"):
        if args.target not in ("all", group):
            continue
        subset = []
        for row in items:
            req = row["requirement"]
            if (req["target"] == "1981") != (group == "1981"):
                continue
            if args.show and not req["id"].startswith(args.show):
                continue
            if args.case and not any(args.case in refs for refs in row["witnesses"].values()):
                continue
            if args.missing == "links" and row["scopes"]:
                continue
            if args.missing == "paired" and "paired" in row["scopes"]:
                continue
            if args.missing in ROLES and row["witnesses"][args.missing]:
                continue
            subset.append(row)
        if subset or args.missing:
            groups[group] = summarize(subset)
            chosen.extend(subset)
    if not chosen and args.show and not args.missing and not args.case:
        parser.error("unknown requirement or target")
    if args.json:
        keys = {k for r in chosen for refs in r["witnesses"].values() for k in refs}
        print(
            json.dumps(
                dict(counts=groups, rows=chosen, evidence={k: index[k] for k in sorted(keys)}),
                ensure_ascii=False,
                indent=2,
            )
        )
    elif args.show:
        for row in chosen:
            describe(row, index)
    elif args.case:
        for row in chosen:
            role = next(k for k in ROLES if args.case in row["witnesses"][k])
            print(row["requirement"]["id"], role, row["requirement"]["behavior"], sep="\t")
    elif args.missing:
        for row in chosen:
            print(row["requirement"]["id"], row["open_check"], sep="\t")
    else:
        print("Counts are per requirement. Roles and evidence scopes overlap.")
        for group, counts in groups.items():
            print(f"{group}  {counts['requirements']} requirements")
            for key in ("roles", "scopes"):
                print("  " + "  ".join(f"{k}={n}" for k, n in counts[key].items()))
            print(f"  all_three={counts['all_three']}  native_only={counts['native_only']}")
            print("  no_links  " + (", ".join(counts["no_links"]) or "-"))


if __name__ == "__main__":
    main()
