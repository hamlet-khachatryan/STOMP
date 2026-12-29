import gemmi
import pytest
from pathlib import Path
from src.debias import omission_sampler as sample

PDB_TEST = str(Path(__file__).parent.parent / "test_data/test_model.pdb")


@pytest.mark.skipif(not PDB_TEST, reason="No PDB files in test_data")
@pytest.mark.parametrize("pdb_file_param", [PDB_TEST])
def test_stochastic_sampler(pdb_file_param: str):
    ids = sample.extract_ids(pdb_file_param, mode="amino_acids")
    assert isinstance(ids, list)
    assert len(ids) > 0
    selectors = ids[:2]
    selection_string = ",".join([" ".join(map(str, i)) for i in selectors])
    selections = sample.stochastic_omission_sampler(
        pdb_file_param,
        omit_type="amino_acids",
        omit_fraction=0.3,
        n_iterations=2,
        always_omit=selection_string,
        seed=42,
    )

    assert isinstance(selections, list)
    assert len(selections) == 6  # 2 cycles x round(1/0.3) blocks (C1)
    for s in selections:
        for sel in selectors:
            assert sel in s


@pytest.mark.parametrize("pdb_file_param", [PDB_TEST])
def test_extract_atom_ids(pdb_file_param: str):
    atom_ids = sample.extract_ids(pdb_file_param, mode="atoms")
    assert isinstance(atom_ids, list)
    assert len(atom_ids) > 0

    for atom in atom_ids[:20]:
        assert isinstance(atom, tuple)
        assert len(atom) == 5


def test_invalid_structure_path():
    with pytest.raises(IOError):
        sample.stochastic_omission_sampler(
            "nonexistent.pdb", omit_type="amino_acids", omit_fraction=0.2
        )


@pytest.mark.parametrize("bad_frac", [-0.1, 0.0, 1.0, 1.5])
@pytest.mark.parametrize("pdb_file_param", [PDB_TEST])
def test_invalid_fraction(bad_frac: float, pdb_file_param: str):
    with pytest.raises(ValueError):
        sample._validate_sampler_inputs(pdb_file_param, bad_frac, None)


@pytest.mark.parametrize("pdb_file_param", [PDB_TEST])
def test_invalid_n_iterations(pdb_file_param: str):
    with pytest.raises(ValueError):
        sample._validate_sampler_inputs(pdb_file_param, 0.2, 0)


@pytest.mark.parametrize("pdb_file_param", [PDB_TEST])
def test_always_omit_with_missing_selectors(pdb_file_param: str):
    ids = sample.extract_ids(pdb_file_param, mode="amino_acids")
    assert ids, "PDB should yield amino-acid ids for this test"

    real_selector = ids[0]
    absent_selector_1 = ("Z", 99999, "FOO")
    absent_selector_2 = ("Z", 99998, "BAR")
    selectors = [real_selector, absent_selector_1, absent_selector_2]
    selection_string = ",".join([" ".join(map(str, i)) for i in selectors])

    selections = sample.stochastic_omission_sampler(
        pdb_file_param,
        omit_type="amino_acids",
        omit_fraction=0.3,
        n_iterations=1,
        always_omit=selection_string,
        seed=7,
    )
    assert isinstance(selections, list)
    assert len(selections) > 0

    for s in selections:
        assert real_selector in s
        assert absent_selector_1 not in s
        assert absent_selector_2 not in s


def test_each_unit_omitted_once_per_cycle():
    ids = sample.extract_ids(PDB_TEST, mode="atoms")
    selections = sample.stochastic_omission_sampler(
        PDB_TEST, omit_type="atoms", omit_fraction=0.1, n_iterations=3, seed=1
    )
    for cycle in range(3):
        omitted = [u for s in selections[cycle * 10:(cycle + 1) * 10] for u in s]
        assert sorted(omitted) == sorted(ids)


def test_map_count_is_iterations_times_blocks():
    selections = sample.stochastic_omission_sampler(
        PDB_TEST, omit_type="atoms", omit_fraction=0.1, n_iterations=3, seed=1
    )
    assert len(selections) == 3 * 10


def test_block_sizes_differ_by_at_most_one():
    selections = sample.stochastic_omission_sampler(
        PDB_TEST, omit_type="atoms", omit_fraction=0.15, n_iterations=2, seed=1
    )
    sizes = [len(s) for s in selections]
    assert len(sizes) == 2 * 7
    assert max(sizes) - min(sizes) <= 1


def test_extract_ids_keeps_hetatm_residue_of_polymer(tmp_path):
    st = gemmi.read_structure(PDB_TEST)
    chain = st[0]["A"]
    residue = chain[len(chain) // 2]
    residue.name = "MSE"
    residue.het_flag = "H"
    model = tmp_path / "mse.pdb"
    st.write_pdb(str(model))

    ids = sample.extract_ids(model, mode="amino_acids")
    assert ("A", residue.seqid.num, "MSE") in ids
    assert len(ids) == len(sample.extract_ids(PDB_TEST, mode="amino_acids"))
    assert not {i[2] for i in ids} & {"HOH", "EDO", "LIG"}


@pytest.mark.parametrize("ending", ["ter", "no_ter", "cif"])
@pytest.mark.parametrize(
    "names",
    [
        ["SEP", "TPO", "PTR", "CSO", "KCX", "LLP", "MLY", "HYP", "DAL", "CRO"],
        ["SEC", "MSE", "PYL", "SEP"],  # gemmi ends the polymer at a HETATM SEC or PYL
        ["UNK", "ZZZ", "ALA", "MSE"],  # unknown and standard names
    ],
)
def test_extract_ids_keeps_every_bonded_hetatm_residue(tmp_path, names, ending):
    st = gemmi.read_structure(PDB_TEST)
    chain = st[0]["A"]
    indices = [0, len(chain) - 1, *range(20, 20 + 2 * len(names), 2)][: len(names)]
    expected = set()
    for i, name in zip(indices, names):
        chain[i].name = name
        chain[i].het_flag = "H"
        expected.add(("A", chain[i].seqid.num, name))
    model = tmp_path / ("m.cif" if ending == "cif" else "m.pdb")
    if ending == "cif":
        st.setup_entities()
        st.make_mmcif_document().write_file(str(model))
    else:
        st.write_pdb(str(model))
    if ending == "no_ter":
        lines = model.read_text().splitlines(True)
        model.write_text("".join(x for x in lines if not x.startswith("TER")))

    assert set(sample.polymer_hetatm_ids(gemmi.read_structure(str(model)))) == expected
    ids = sample.extract_ids(model, mode="amino_acids")
    assert expected <= set(ids)
    assert len(ids) == len(sample.extract_ids(PDB_TEST, mode="amino_acids"))


@pytest.mark.parametrize("name", ["GLU", "MSE", "ZZZ"])
def test_extract_ids_ignores_free_amino_acid(tmp_path, name):
    st = gemmi.read_structure(PDB_TEST)
    chain = st[0]["A"]
    free = chain[40].clone()
    free.name = name
    free.het_flag = "H"
    free.seqid = gemmi.SeqId(9000, " ")
    for atom in free:
        atom.pos += gemmi.Position(40, 40, 40)
    chain.add_residue(free, -1)
    model = tmp_path / "free.pdb"
    st.write_pdb(str(model))
    assert sample.polymer_hetatm_ids(gemmi.read_structure(str(model))) == []


def _always_omitted(selector, mode):
    """
    Units present in every selection
    """

    selections = sample.stochastic_omission_sampler(
        PDB_TEST,
        omit_type=mode,
        omit_fraction=0.1,
        n_iterations=1,
        always_omit=selector,
        seed=1,
    )
    return set.intersection(*(set(s) for s in selections))


def _residue_with_ca_altlocs():
    """
    (number, name) of a residue whose CA has altlocs A and B
    """

    ids = sample.extract_ids(PDB_TEST, mode="atoms")
    return next((i[1], i[2]) for i in ids if i[0] == "A" and i[3:] == ("CA", "B"))


@pytest.mark.parametrize(
    "mode, template, keep",
    [
        ("amino_acids", "A {num}", lambda i: True),
        ("amino_acids", "A {num} {name}", lambda i: True),
        ("amino_acids", "A {num},", lambda i: True),
        ("atoms", "A {num}", lambda i: True),
        ("atoms", "A {num} {name}", lambda i: True),
        ("atoms", "A {num} CA", lambda i: i[3] == "CA"),
        ("atoms", "A {num} {name} CA", lambda i: i[3] == "CA"),
        ("atoms", "A {num} {name} CA B", lambda i: i[3:] == ("CA", "B")),
        ("atoms", "A {num} CA, ", lambda i: i[3] == "CA"),
    ],
)
def test_always_omit_selector_matches(mode, template, keep, capsys):
    num, name = _residue_with_ca_altlocs()
    expected = {
        i
        for i in sample.extract_ids(PDB_TEST, mode=mode)
        if i[:2] == ("A", num) and keep(i)
    }
    assert expected
    assert _always_omitted(template.format(num=num, name=name), mode) == expected
    assert "Warning" not in capsys.readouterr().out


@pytest.mark.parametrize(
    "mode, template",
    [
        ("amino_acids", "A"),
        ("atoms", "A"),
        ("amino_acids", "A {num} CA"),
        ("amino_acids", "A {num} {name} CA"),
        ("amino_acids", "A {num} {name} CA B"),
        ("amino_acids", "A {num} FOO"),
        ("atoms", "A {num} FOO"),
    ],
)
def test_always_omit_selector_without_match_warns(mode, template, capsys):
    num, name = _residue_with_ca_altlocs()
    selector = template.format(num=num, name=name)
    assert _always_omitted(selector, mode) == set()
    out = capsys.readouterr().out
    assert f"Warning: always_omit selector '{selector}' matches nothing" in out
