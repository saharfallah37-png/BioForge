"""Run python test_bioforge.py input OR python test_bioforge.py report beside main.py."""
import sys
import io
from contextlib import redirect_stdout
from copy import deepcopy
from itertools import product
from main import parse_fasta, generate_strands, generate_report


def test_input():
    invalid = [None, 123, [], {}, "", " ", "demo\nAC", ">\nAC", ">  \nG",
               ">demo", ">a\n Nn ", ">a\nATX", ">a\nAT1", ">a\nA-C",
               ">a\nA\n>b\nT", ">a\nAU", ">a\n   "]
    for raw in invalid:
        assert parse_fasta(raw) is None, repr(raw)
    valid = [
        (">a\na", "a", "A"),
        (">a b\nat n\nGc", "a b", "ATGC"),
        (">a  b\r\nAC\r\nTG", "a  b", "ACTG"),
        (">x\n\nAC\n\nTG\n", "x", "ACTG"),
        (">test_len_4 | a protein of length 5\nagct NNN ATGAAA GCATTTGGGTAG GTC",
         "test_len_4 | a protein of length 5", "AGCTATGAAAGCATTTGGGTAGGTC")]
    for raw, name, sequence in valid:
        assert parse_fasta(raw) == {"id": name, "sequence": sequence}, raw
    print("Parser:", len(valid), "valid,", len(invalid), "invalid passed")
    table = str.maketrans("ATCG", "TAGC")
    count = 0
    for size in range(1, 6):
        for letters in product("ATCG", repeat=size):
            seq = "".join(letters)
            assert generate_strands(seq) == dict(forward=seq, reverse_complement=seq.translate(table)[::-1]), seq
            count += 1
    assert generate_strands(parse_fasta(valid[-1][0])["sequence"]) == dict(
        forward=valid[-1][2], reverse_complement="GACCTACCCAAATGCTTTCATAGCT")
    print("Strands:", count, "short cases and one linked sample passed")


def test_report():
    header = "======= BioForge Analysis Report =======\nID | Length | MW (kDa) | Strand"
    cases = [
        ([], []), ([552.69], [(1,"0.55")]),
        ([500,700,700], [(2,"0.70"),(3,"0.70"),(1,"0.50")]),
        ([500,1500,200000], [(3,"200.00"),(2,"1.50"),(1,"0.50")]),
        ([501,502], [(2,"0.50"),(1,"0.50")]),
        ([9999,10000], [(2,"10.00"),(1,"10.00")]),
        ([800,800,800], [(1,"0.80"),(2,"0.80"),(3,"0.80")]),
        ([1234.56], [(1,"1.23")])]
    for weights, expected in cases:
        rows = [dict(protein_id=f"BFG_{i:03}", length=4+i, mw=w,
                     strand="forward" if i%2 else "reverse_complement")
                for i,w in enumerate(weights,1)]
        original = deepcopy(rows)
        output = io.StringIO()
        with redirect_stdout(output):
            result = generate_report(rows)
        assert not output.getvalue() and rows == original, weights
        lines = [header] if expected else ["No valid proteins found."]
        for i, mass in expected:
            lines.append(f"BFG_{i:03} | {4+i} | {mass} | {original[i-1]['strand']}")
        assert result == "\n".join(lines), (weights, result)
    print("Report:", len(cases), "passed")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (["input"], ["report"]):
        sys.exit("Run python test_bioforge.py input or python test_bioforge.py report without -O")
    if sys.argv[1] == "input":
        test_input()
    else:
        test_report()
