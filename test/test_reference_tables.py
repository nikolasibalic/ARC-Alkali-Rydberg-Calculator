# ruff: noqa: E741
"""
Tests of the tables that ARC keeps in its shared database.

Every test runs in new processes, with HOME set to a temporary folder, so that
it never touches the real ~/.arc-data. ARC finds its data folder when it is
imported, so this file must not import arc at the top.
"""

import multiprocessing
import os
import time
import traceback

import pytest

# 5S1/2 -> 5P3/2 of Rb87, from the literature file
LITERATURE_DME = 5.978
TRANSITION = (5, 0, 0.5, 5, 1, 1.5)

# Sr88 with preferQuantumDefects=False, as ARC 4b4573e calculated them,
# for the states (n, l, j, s)
SR_ENERGIES = {
    (5, 0, 0, 0): -5.694867028492927,
    (5, 1, 1, 0): -3.0046007341738696,
    (6, 0, 1, 1): -2.094518034604268,
    (5, 1, 2, 1): -3.847682868846963,
    (4, 2, 2, 0): -0.0011527644717437373,
    (10, 0, 0, 0): -0.3000460296874161,
    (20, 1, 1, 0): -0.045527026884156996,
    (60, 0, 0, 0): -0.00422812595603439,
}
SR_HIGHEST_MEASURED_N = 84


@pytest.fixture(autouse=True)
def temporaryHome(tmp_path, monkeypatch):
    for variable in ("HOME", "USERPROFILE", "XDG_DATA_HOME"):
        monkeypatch.setenv(variable, str(tmp_path))


def _child(queue, function, args):
    try:
        function(*args)
        queue.put(None)
    except BaseException:  # ARC calls exit() on database errors
        queue.put(traceback.format_exc())
        for argument in args:  # do not leave the other processes waiting
            if hasattr(argument, "abort"):
                argument.abort()


def _runInProcesses(*calls):
    """Runs (function, *args) calls in parallel and reports their errors."""
    context = multiprocessing.get_context("spawn")
    queue = context.Queue()
    processes = [
        context.Process(target=_child, args=(queue, call[0], call[1:]))
        for call in calls
    ]
    for process in processes:
        process.start()
    try:
        errors = [queue.get(timeout=120) for _ in processes]
    finally:
        for process in processes:
            process.join(timeout=10)
            process.kill()
    errors = [error for error in errors if error is not None]
    assert not errors, "\n".join(errors)


def _literatureDME(atom):
    return atom.getReducedMatrixElementJ(*TRANSITION)


def _barrier(parties):
    return multiprocessing.get_context("spawn").Barrier(parties)


def _appendRow(atom, fileName, row):
    with open(os.path.join(atom.dataFolder, fileName), "r+") as f:
        content = f.read().rstrip("\n")
        f.seek(0)
        f.write(content + "\n" + row)


def _indices(atom):
    return {
        name
        for (name,) in atom.conn.execute(
            "SELECT name FROM sqlite_master "
            "WHERE type='index' AND name LIKE 'compositeIndex%'"
        )
    }


def _setSentinels(atom):
    atom.conn.execute("UPDATE literatureDME SET dme=123")
    atom.conn.execute("UPDATE hfsDataAB SET hfsA=456")
    atom.conn.commit()


def _sentinels(atom):
    return [
        atom.conn.execute(query).fetchone()[0]
        for query in (
            "SELECT MAX(dme) FROM literatureDME",
            "SELECT MAX(hfsA) FROM hfsDataAB",
        )
    ]


def _checkUnchangedIsSkipped():
    from arc import Rubidium87

    _setSentinels(Rubidium87())
    assert _sentinels(Rubidium87()) == [123, 456]


def _checkChangedCSVIsRebuilt():
    from arc import Rubidium87

    atom = Rubidium87()
    assert _literatureDME(atom) == pytest.approx(LITERATURE_DME, abs=1e-3)
    before = _indices(atom)

    _appendRow(
        atom,
        atom.literatureDMEfilename,
        '5;0;0.5;5;1;1.5;6.0;"test";1;0.0;"test";"test"',
    )
    _appendRow(
        atom,
        atom.hyperfineStructureData,
        '99,0,0.5,1.0,2.0,0,0,0,comment,"test","test"',
    )
    changed = Rubidium87()

    assert _literatureDME(changed) == pytest.approx(6.0)
    assert changed.getHFSCoefficients(99, 0, 0.5) == (1.0, 2.0)
    assert not before & _indices(changed)
    # a connection opened before the rebuild sees the new table
    assert _literatureDME(atom) == pytest.approx(6.0)


def _checkTableFromOlderVersionIsRebuilt():
    from arc import Rubidium87

    atom = Rubidium87()
    stamped = _indices(atom)
    # what ARC without stamps does on every start, here before its insert
    atom.conn.execute("DROP TABLE literatureDME")
    atom.conn.execute(
        "CREATE TABLE literatureDME (n1, l1, j1_x2, n2, l2, j2_x2, dme,"
        " typeOfSource, errorEstimate, comment, ref, refdoi)"
    )
    atom.conn.execute(
        "CREATE INDEX compositeIndex ON literatureDME (n1,l1,j1_x2,n2,l2,j2_x2)"
    )
    atom.conn.commit()

    rebuilt = Rubidium87()

    assert _indices(rebuilt) == stamped
    assert _literatureDME(rebuilt) == pytest.approx(LITERATURE_DME, abs=1e-3)


def _checkFailedRebuildKeepsOldTable():
    import sqlite3

    from arc import Rubidium87

    class FailingInsert(Rubidium87):
        def _databaseInit(self):
            super()._databaseInit()
            self.conn.set_authorizer(
                lambda action, table, *_: (
                    sqlite3.SQLITE_DENY
                    if action == sqlite3.SQLITE_INSERT
                    and table == "literatureDME"
                    else sqlite3.SQLITE_OK
                )
            )

    atom = Rubidium87()
    query = "SELECT * FROM literatureDME"
    rows = atom.conn.execute(query).fetchall()
    indices = _indices(atom)
    _appendRow(
        atom,
        atom.literatureDMEfilename,
        '5;0;0.5;5;1;1.5;6.0;"test";1;0.0;"test";"test"',
    )

    with pytest.raises(SystemExit):
        FailingInsert()

    assert atom.conn.execute(query).fetchall() == rows
    assert _indices(atom) == indices


def _checkDivalentTableIsNotRebuilt():
    from arc import Strontium88

    atom = Strontium88()
    atom.conn.execute("INSERT INTO literatureDME (dme) VALUES (123)")
    atom.conn.commit()
    atom = Strontium88()
    query = "SELECT dme FROM literatureDME"
    assert atom.conn.execute(query).fetchall() == [(123,)]


def _checkSkippedStartKeepsEnergyLevels():
    from arc import Strontium88

    def check(atom):
        assert atom.NISTdataLevels == SR_HIGHEST_MEASURED_N
        for (n, l, j, s), energy in SR_ENERGIES.items():
            assert atom.getEnergy(n, l, j, s=s) == pytest.approx(
                energy, rel=1e-12
            )

    def schemaVersion(atom):
        return atom.conn.execute("PRAGMA schema_version").fetchone()[0]

    first = Strontium88(preferQuantumDefects=False)
    check(first)
    before = schemaVersion(first)
    second = Strontium88(preferQuantumDefects=False)
    check(second)
    # ARC did not drop or create any table
    assert schemaVersion(second) == before


def _checkChangedEnergyLevelsAreStored():
    from arc import Strontium88

    class OtherThreshold(Strontium88):
        ionisationEnergy = Strontium88.ionisationEnergy + 1

    def energy(atomClass, n=20):
        atom = atomClass(preferQuantumDefects=False)
        return atom.getEnergy(n, 1, 1, s=0)

    expected = SR_ENERGIES[20, 1, 1, 0]
    assert energy(Strontium88) == pytest.approx(expected)
    assert energy(OtherThreshold) == pytest.approx(expected - 1)
    assert energy(Strontium88) == pytest.approx(expected)

    atom = Strontium88()
    _appendRow(atom, atom.levelDataFromNIST, "200,1,0,1,45000.0,[x],1")
    changed = Strontium88(preferQuantumDefects=False)
    assert changed.NISTdataLevels == 200
    assert changed._getSavedEnergy(200, 1, 1, s=0) != 0


@pytest.mark.parametrize(
    "scenario",
    [
        _checkUnchangedIsSkipped,
        _checkChangedCSVIsRebuilt,
        _checkTableFromOlderVersionIsRebuilt,
        _checkFailedRebuildKeepsOldTable,
        _checkDivalentTableIsNotRebuilt,
        _checkSkippedStartKeepsEnergyLevels,
        _checkChangedEnergyLevelsAreStored,
    ],
)
def testReferenceTables(scenario):
    _runInProcesses((scenario,))


def _setUpDataFolder():
    import arc  # noqa: F401


def _startAtom(barrier, atomName):
    import arc

    barrier.wait(timeout=60)
    getattr(arc, atomName)()


@pytest.mark.parametrize("atomName", ["Rubidium87", "Strontium88"])
def testProcessesStartingOnNewDatabase(atomName):
    _runInProcesses((_setUpDataFolder,))

    barrier = _barrier(5)
    _runInProcesses(*[(_startAtom, barrier, atomName)] * 5)


def _prepareRubidium():
    """Creates the database and a second literature file with equal values."""
    from arc import Rubidium87

    atom = Rubidium87()
    # store the calculated value too, so that a reader that does not find the
    # literature value gets this one without an error
    atom.getRadialMatrixElement(*TRANSITION, useLiterature=False)
    source = os.path.join(atom.dataFolder, atom.literatureDMEfilename)
    with open(source) as f:
        content = f.read()
    # repeat the first transition: the same values in a different file
    with open(os.path.join(atom.dataFolder, "variant.csv"), "w") as f:
        f.write(content + "\n" + content.splitlines()[1])


def _prepareStrontium():
    """Creates the database and a second file with one level more."""
    from arc import Strontium88

    atom = Strontium88()
    source = os.path.join(atom.dataFolder, atom.levelDataFromNIST)
    with open(source) as f:
        content = f.read()
    with open(os.path.join(atom.dataFolder, "variant.csv"), "w") as f:
        f.write(content.rstrip("\n") + "\n200,1,0,1,45000.0,[x],1")


def _useRubidium(barrier, rebuilds):
    from arc import Rubidium87

    class Variant(Rubidium87):
        literatureDMEfilename = "variant.csv"

    def check(atom):
        assert _literatureDME(atom) == pytest.approx(LITERATURE_DME, abs=1e-3)
        atom.getHFSCoefficients(5, 0, 0.5)

    _repeat(barrier, rebuilds, Rubidium87, Variant, check)


def _useStrontium(barrier, rebuilds):
    from arc import Strontium88

    class Variant(Strontium88):
        levelDataFromNIST = "variant.csv"

    def check(atom):
        # without the measured level, ARC would use the quantum defect formula
        assert atom.getEnergy(20, 1, 1, s=0) == pytest.approx(
            SR_ENERGIES[20, 1, 1, 0], rel=1e-9
        )

    _repeat(
        barrier,
        rebuilds,
        lambda: Strontium88(preferQuantumDefects=False),
        lambda: Variant(preferQuantumDefects=False),
        check,
    )


def _repeat(barrier, rebuilds, create, createVariant, check, seconds=3.0):
    atom = create()
    barrier.wait(timeout=60)
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        if rebuilds:
            # switching between two data files forces a rebuild every time
            createVariant()
            create()
        else:
            check(atom)


@pytest.mark.parametrize(
    "prepare, use",
    [(_prepareRubidium, _useRubidium), (_prepareStrontium, _useStrontium)],
)
def testReadersDuringRebuilds(prepare, use):
    _runInProcesses((prepare,))

    barrier = _barrier(5)
    _runInProcesses(*[(use, barrier, i < 2) for i in range(5)])


# elements that the two processes below calculate: (atom, method, states)
NEW_ELEMENTS = [
    ("Rubidium87", "getRadialMatrixElement", (20, 0, 0.5, 21, 1, 1.5)),
    ("Rubidium87", "getQuadrupoleMatrixElement", (20, 0, 0.5, 21, 2, 2.5)),
    ("Strontium88", "getRadialMatrixElement", (20, 0, 1, 21, 1, 2, 1)),
    ("Strontium88", "getQuadrupoleMatrixElement", (20, 0, 1, 21, 2, 2, 1)),
]


def _forgetElement(atomName, method, states):
    import arc

    atom = getattr(arc, atomName)()
    table = "quadrupoleME" if "Quadrupole" in method else "dipoleME"
    columns = [
        row[1] for row in atom.conn.execute("PRAGMA table_info(%s)" % table)
    ][:-1]
    values = list(states)
    if atomName == "Rubidium87":  # this table stores 2j
        values[2], values[5] = 2 * values[2], 2 * values[5]
    atom.conn.execute(
        "DELETE FROM %s WHERE %s"
        % (table, " AND ".join(name + "=?" for name in columns)),
        values,
    )
    atom.conn.commit()


def _calculateElement(barrier, atomName, method, states):
    import arc

    atom = getattr(arc, atomName)()
    # Wait in the middle of the calculation, when both processes have found
    # that the database does not have the element yet.
    name = "radialWavefunction"
    if atomName == "Strontium88":
        kind = "Quadrupole" if "Quadrupole" in method else "Dipole"
        name = "_getRadial%sSemiClassical" % kind
    calculate = getattr(atom, name)
    calculations = []

    def calculateAndWait(*args, **kwargs):
        result = calculate(*args, **kwargs)
        barrier.wait(timeout=60)
        calculations.append(result)
        return result

    setattr(atom, name, calculateAndWait)
    getattr(atom, method)(*states)
    assert calculations, "the database already had the element"


@pytest.mark.parametrize("atomName, method, states", NEW_ELEMENTS)
def testTwoProcessesCalculateTheSameElement(atomName, method, states):
    _runInProcesses((_forgetElement, atomName, method, states))

    barrier = _barrier(2)
    _runInProcesses(
        *[(_calculateElement, barrier, atomName, method, states)] * 2
    )
