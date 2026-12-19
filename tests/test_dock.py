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


def test_read_poses(tmp_path):
    from dock2dyn.dock import read_poses

    f = tmp_path / "docked.pdbqt"
    f.write_text("MODEL 1\nREMARK VINA RESULT:    -5.456      0.000      0.000\n"
                 "ENDMDL\nMODEL 2\nREMARK VINA RESULT:    -3.100      8.000      9.000\n"
                 "ENDMDL\n")
    poses = read_poses(f)
    assert [p.mode for p in poses] == [1, 2]
    assert poses[0].affinity == -5.456
    assert poses[1].affinity == -3.1
