from dock2dyn.dock import parse_vina_log

SAMPLE = """
mode |   affinity | dist from best mode
     | (kcal/mol) | rmsd l.b.| rmsd u.b.
-----+------------+----------+----------
   1       -5.456          0          0
   2       -5.455    0.05714      1.973
"""


def test_parse_vina_log():
    poses = parse_vina_log(SAMPLE)
    assert len(poses) == 2
    assert poses[0].mode == 1
    assert poses[0].affinity == -5.456
