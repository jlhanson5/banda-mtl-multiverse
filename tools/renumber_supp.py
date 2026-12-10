# renumber_supp.py — supplementary tables and figures renumbered in order of first citation.
# Jamie, 2026-12-10: "Renumber by first citation (Recommended)". Order = first citation in the main text
# (Jamie's clean 2026-12-10 manuscript), then in the Supplementary Results. Old Table S15 (expanded-STRAIN
# scores used) goes just before the other expanded-STRAIN tables, and the main text cites it with them.
# Old number -> new number. renum() rewrites every "Table(s)/Figure(s) S.." citation in a string in one pass.
import re

MAP_T = {19: 1, 12: 2, 14: 3, 1: 4, 3: 5, 2: 6, 5: 7, 4: 8, 11: 9, 7: 10, 8: 11, 6: 12, 9: 13, 10: 14,
         13: 15, 15: 16, 16: 17, 17: 18, 18: 19}
MAP_F = {1: 1, 10: 2, 11: 3, 5: 4, 2: 5, 12: 6, 3: 7, 4: 8, 7: 9, 6: 10, 8: 11, 9: 12, 13: 13, 14: 14, 15: 15}
assert sorted(MAP_T) == sorted(MAP_T.values()) == list(range(1, 20))
assert sorted(MAP_F) == sorted(MAP_F.values()) == list(range(1, 16))

CITE = re.compile(r"\b(Tables?|Figures?) (S\d+(?:(?:, and |, | and | to |–|-)S\d+)*)")


def fmt(nums):
    nums = sorted(set(nums))
    if len(nums) == 1:
        return f"S{nums[0]}"
    if len(nums) >= 3 and nums == list(range(nums[0], nums[-1] + 1)):
        return f"S{nums[0]} to S{nums[-1]}"
    if len(nums) == 2:
        return f"S{nums[0]} and S{nums[1]}"
    return ", ".join(f"S{n}" for n in nums[:-1]) + f" and S{nums[-1]}"


def renum(text):
    def rep(m):
        kind, g = m.group(1), m.group(2)
        nums = [int(x) for x in re.findall(r"S(\d+)", g)]
        if " to " in g or "–" in g or "-" in g:
            assert len(nums) == 2, g
            nums = list(range(nums[0], nums[1] + 1))
        mp = MAP_T if kind.startswith("Table") else MAP_F
        new = [mp[n] for n in nums]
        if len(new) > 1 and not kind.endswith("s"):
            kind += "s"
        return f"{kind} {fmt(new)}"
    return CITE.sub(rep, text)


if __name__ == "__main__":
    for s in ["Supplementary Table S19", "Supplementary Tables S9 and S10", "Supplementary Tables S6 and S7",
              "Supplementary Tables S15 to S18", "Supplementary Figures S13 to S15", "Table S12; Supplementary Figure S2",
              "Supplementary Figures S6 and S8"]:
        print(s, "->", renum(s))
