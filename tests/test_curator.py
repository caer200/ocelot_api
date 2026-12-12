import datetime
from types import SimpleNamespace
from unittest.mock import Mock

import anytree
import pytest
import pymongo
from license_expression import ExpressionError

from ocelot.curator.DataSchema import CuratedData, DataAccess, DataEntry, DataProvider, DataSchemaError
from ocelot.curator.DatabaseSchema import DbSchemaTree, hashstring


def test_provider_and_access_serialization():
    provider = DataProvider("Jane Doe", "Example University", "https://example.org")
    access = DataAccess(provider, datetime.date(2020, 1, 2), None)
    assert repr(provider) == "Jane_Doe-EU"
    assert repr(access) == "Jane_Doe-EU-2020-01-02"
    assert access.as_dict()["license"] is None
    restored = DataAccess.from_dict(access.as_dict())
    assert restored.license is None
    assert repr(restored) == repr(access)


@pytest.mark.parametrize("spdx", ["MIT", "MIT OR Apache-2.0"])
def test_spdx_license_round_trip(spdx):
    provider = DataProvider("Jane Doe", "Example University", "https://example.org")
    access = DataAccess(provider, datetime.date(2020, 1, 2), spdx)
    assert DataAccess.from_dict(access.as_dict()).license == spdx


def test_unknown_license_rejected():
    provider = DataProvider("Jane Doe", "Example University", "https://example.org")
    with pytest.raises(ExpressionError):
        DataAccess(provider, datetime.date(2020, 1, 2), "not-a-license")


@pytest.mark.parametrize("documents,expected_error", [([], "no results"), ([{}, {}], "multiple results")])
def test_mongo_query_rejects_missing_or_multiple_results(monkeypatch, documents, expected_error):
    class Cursor:
        def limit(self, size):
            assert size == 2
            return iter(documents[:size])

    collection = SimpleNamespace(find=lambda query: Cursor())
    client = {"db": {"DataEntry": collection}}
    monkeypatch.setattr(pymongo, "MongoClient", lambda **kwargs: client)
    with pytest.raises(DataSchemaError, match=expected_error):
        DataEntry.from_mongo("id", "mongodb://localhost", "db")


def test_mongo_query_returns_single_result(monkeypatch):
    class Cursor:
        def limit(self, size):
            return iter([{"_id": "test"}])

    collection = SimpleNamespace(find=lambda query: Cursor())
    client = {"db": {"DataEntry": collection}}
    monkeypatch.setattr(pymongo, "MongoClient", lambda **kwargs: client)
    monkeypatch.setattr(DataEntry, "from_dict", classmethod(lambda cls, doc: doc))
    assert DataEntry.from_mongo({"_id": "test"}, "mongodb://localhost", "db") == {"_id": "test"}


@pytest.mark.parametrize(
    "existing,overwrite,acknowledged,expected,updated",
    [(None, False, True, True, True), (None, False, False, False, True),
     ({"_id": "entry"}, False, True, False, False), ({"_id": "entry"}, True, True, True, True)],
)
def test_mongo_insert_branches(monkeypatch, existing, overwrite, acknowledged, expected, updated):
    collection = Mock()
    collection.find_one.return_value = existing
    collection.update_one.return_value = SimpleNamespace(acknowledged=acknowledged, matched_count=1)
    monkeypatch.setattr(pymongo, "MongoClient", lambda **kwargs: {"db": {"DataEntry": collection}})
    access = DataAccess(DataProvider("Jane", "University", ""), datetime.date(2020, 1, 1), "MIT")
    entry = DataEntry({"value": 42}, access, "entry")
    assert entry.mongo_insert("mongodb://localhost", "db", overwrite=overwrite) is expected
    if updated:
        args, kwargs = collection.update_one.call_args
        assert args[0] == {"_id": "entry"}
        assert args[1]["$set"]["data_content"] == {"value": 42}
        assert kwargs.get("upsert", False) is (existing is None)
    else:
        collection.update_one.assert_not_called()


@pytest.mark.parametrize("raw_exists", [False, True])
def test_curated_data_checks_raw_parent(monkeypatch, raw_exists):
    raw = Mock()
    raw.find_one.return_value = {"_id": "raw"} if raw_exists else None
    curated = Mock()
    curated.find_one.return_value = None
    curated.update_one.return_value = SimpleNamespace(acknowledged=True)
    monkeypatch.setattr(pymongo, "MongoClient", lambda **kwargs: {"db": {"RawData": raw, "CuratedData": curated}})
    access = DataAccess(DataProvider("Jane", "University", ""), datetime.date(2020, 1, 1), None)
    entry = CuratedData({"result": 1}, access, "new", {"rawdataid": "raw"})
    assert entry.mongo_insert("mongodb://localhost", "db") is raw_exists
    raw.find_one.assert_called_once_with({"_id": "raw"})
    assert curated.update_one.called is raw_exists


def test_database_schema_tree_traversal():
    root = anytree.Node("root")
    anytree.Node("child", parent=root)
    tree = DbSchemaTree(root, origin="origin", workflow="flow", paramset="params")
    assert tree._id == hashstring("flowparamsorigin")
    assert [node.name for node in tree.nodes] == ["root", "child"]
