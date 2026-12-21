#!/usr/bin/env python3
"""Deterministic tests for dsh-provenance-v1 helpers.

Run exactly:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_provenance.py
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import provenance as prov  # noqa: E402

import numpy as np  # noqa: E402


def write_bytes(path: Path, data: bytes) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return path


def discrete_doc(**overrides):
    doc = {
        "witness_id": "selftest-d3-M2-v1",
        "kind": "discrete_z7",
        "d": 3,
        "claimed_M": 2,
        "points": [[0, 0, 0], [2, 2, 2]],
        "source": {"pod": "selftest", "agent": "unit", "method": "synthetic"},
        "notes": "format fixture only; not a record claim",
    }
    doc.update(overrides)
    return doc


def torus_doc(**overrides):
    doc = {
        "witness_id": "selftest-torus-d2-M2-v1",
        "kind": "continuous_torus",
        "d": 2,
        "claimed_M": 2,
        "points": [["0", "1/2"], ["1", "3/2"]],
        "source": {"pod": "selftest", "agent": "unit", "method": "synthetic"},
    }
    doc.update(overrides)
    return doc


class TestByteHashing(unittest.TestCase):
    def test_nist_vectors(self):
        self.assertEqual(
            prov.sha256_bytes(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
        )
        self.assertEqual(
            prov.sha256_bytes(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
        )
        self.assertEqual(
            prov.sha256_bytes(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
            "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
        )

    def test_raw_sha256_chunking(self):
        expected = prov.sha256_bytes(b"abc")
        with tempfile.TemporaryDirectory() as tmp:
            path = write_bytes(Path(tmp) / "abc.bin", b"abc")
            for chunk in (1, 2, 64, 1 << 20):
                self.assertEqual(prov.raw_sha256(path, chunk_size=chunk), expected)
            with self.assertRaises(ValueError):
                prov.raw_sha256(path, chunk_size=0)

    def test_raw_bytes_are_identity_not_whitespace_normalized(self):
        with tempfile.TemporaryDirectory() as tmp:
            a = write_bytes(Path(tmp) / "a.json", b'{"a":1}\n')
            b = write_bytes(Path(tmp) / "b.json", b'{"a":1}')
            self.assertNotEqual(prov.raw_sha256(a), prov.raw_sha256(b))


class TestCanonicalJSON(unittest.TestCase):
    def test_exact_canonical_bytes(self):
        obj = {"b": [1, 2, {"z": None, "a": True}], "a": "\u00e9"}
        self.assertEqual(
            prov.canonical_json_bytes(obj),
            '{"a":"\u00e9","b":[1,2,{"a":true,"z":null}]}'.encode("utf-8"),
        )

    def test_key_order_is_irrelevant(self):
        a = {"b": 2, "a": {"y": [1, 2], "x": "z"}}
        b = {"a": {"x": "z", "y": [1, 2]}, "b": 2}
        self.assertEqual(prov.canonical_json_bytes(a), prov.canonical_json_bytes(b))
        self.assertEqual(prov.canonical_json_sha256(a), prov.canonical_json_sha256(b))

    def test_strict_mode_rejects_floats(self):
        with self.assertRaises(prov.CanonicalJSONError):
            prov.canonical_json_bytes({"x": 1.0})
        with self.assertRaises(prov.CanonicalJSONError):
            prov.canonical_json_sha256({"x": 0.5})
        # Diagnostic profile is explicit and opt-in only.
        self.assertEqual(prov.canonical_json_bytes({"x": 1.5}, allow_floats=True), b'{"x":1.5}')
        with self.assertRaises(prov.CanonicalJSONError):
            prov.canonical_json_bytes({"x": float("nan")}, allow_floats=True)
        with self.assertRaises(prov.CanonicalJSONError):
            prov.canonical_json_bytes({"x": float("inf")}, allow_floats=True)

    def test_big_integers_and_bool_distinction(self):
        self.assertEqual(prov.canonical_json_bytes({"n": 10**60}), b'{"n":' + str(10**60).encode() + b"}")
        self.assertEqual(prov.canonical_json_bytes([True, 1, False, 0]), b"[true,1,false,0]")

    def test_unicode_normalization_not_performed(self):
        nfc = {"s": "\u00e9"}
        nfd = {"s": "e\u0301"}
        self.assertNotEqual(prov.canonical_json_bytes(nfc), prov.canonical_json_bytes(nfd))

    def test_loads_strict_rejections(self):
        with self.assertRaises(prov.CanonicalJSONError):
            prov.loads_strict('{"a":1,"a":2}')
        with self.assertRaises(prov.CanonicalJSONError):
            prov.loads_strict('{"a":1.0}')
        with self.assertRaises(prov.CanonicalJSONError):
            prov.loads_strict('{"a":1e3}')
        with self.assertRaises(prov.CanonicalJSONError):
            prov.loads_strict('{"a":NaN}')
        with self.assertRaises(prov.CanonicalJSONError):
            prov.loads_strict('{"a":Infinity}')
        with self.assertRaises(prov.CanonicalJSONError):
            prov.loads_strict("{not json}")
        # Diagnostic opt-in accepts finite floats only.
        self.assertEqual(prov.loads_strict('{"r":1.5}', allow_floats=True), {"r": 1.5})
        with self.assertRaises(prov.CanonicalJSONError):
            prov.loads_strict('{"r":NaN}', allow_floats=True)

    def test_parse_witness_bytes_frame_and_encoding(self):
        for payload in (
            b"\xef\xbb\xbf{\"a\":1}",
            b'{"a":"\xff"}',
            b"[1,2,3]",
            b'{"a":1.0}',
        ):
            with self.assertRaises(prov.CanonicalJSONError):
                prov.parse_witness_bytes(payload)
        self.assertEqual(prov.parse_witness_bytes(b'{"a":1}'), {"a": 1})


class TestWitnessNormalization(unittest.TestCase):
    def test_discrete_payload(self):
        payload = prov.normalize_witness(discrete_doc())
        self.assertEqual(payload["schema"], "dsh-witness-payload-v1")
        self.assertEqual(payload["points"], [[0, 0, 0], [2, 2, 2]])
        self.assertEqual(payload["actual_M"], 2)
        self.assertEqual(prov.validate_witness_format(discrete_doc()), [])

    def test_torus_rational_spelling_normalizes(self):
        base = prov.normalize_witness(torus_doc())
        spelled = torus_doc(
            points=[[0, "2/4"], ["2/2", "3/2"]]
        )
        other = prov.normalize_witness(spelled)
        self.assertEqual(base["points"], [["0", "1/2"], ["1", "3/2"]])
        self.assertEqual(other["points"], base["points"])
        self.assertEqual(
            prov.canonical_json_sha256(base), prov.canonical_json_sha256(other)
        )
        # Full canonical document hashes still differ (different spelling text).
        self.assertNotEqual(
            prov.canonical_json_sha256(torus_doc()),
            prov.canonical_json_sha256(spelled),
        )

    def test_torus_bad_coordinates(self):
        bad_cases = [
            [["7/2", "0"], ["1", "0"]],
            [[-1, 0], [1, 0]],
            [[0.5, 0], [1, 0]],
            [["0.5", "0"], ["1", "0"]],
            [["1/0", "0"], ["1", "0"]],
            [[" 1/2", "0"], ["1", "0"]],
            [["1/-2", "0"], ["1", "0"]],
        ]
        for points in bad_cases:
            doc = torus_doc(points=points)
            self.assertNotEqual(prov.validate_witness_format(doc), [], msg=repr(points))
            with self.assertRaises(prov.WitnessFormatError):
                prov.normalize_witness(doc)

    def test_discrete_bad_coordinates(self):
        for points in (
            [[0, 0, 7], [1, 1, 1]],
            [[0, 0, 0.0], [1, 1, 1]],
            [[0, 0], [1, 1, 1]],
            [[0, 0, True], [1, 1, 1]],
            [[0, 0, -1], [1, 1, 1]],
        ):
            doc = discrete_doc(points=points, claimed_M=len(points))
            errors = prov.validate_witness_format(doc)
            self.assertNotEqual(errors, [], msg=repr(points))

    def test_format_errors(self):
        doc = discrete_doc(claimed_M=3)
        errors = prov.validate_witness_format(doc)
        self.assertTrue(any("claimed_M" in e for e in errors))
        missing_source = discrete_doc()
        del missing_source["source"]
        self.assertTrue(any("source" in e for e in prov.validate_witness_format(missing_source)))
        self.assertTrue(prov.validate_witness_format(discrete_doc(kind="bogus")))
        self.assertTrue(prov.validate_witness_format(discrete_doc(d=0)))
        self.assertTrue(prov.validate_witness_format(discrete_doc(witness_id="")))
        self.assertTrue(prov.validate_witness_format([]))

    def test_witness_receipt_ok_and_hashes(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "w.json"
            data = json.dumps(discrete_doc(), indent=2).encode("utf-8")
            write_bytes(path, data)
            receipt = prov.witness_receipt(path)
            self.assertEqual(receipt["status"], "ok")
            self.assertEqual(receipt["format_errors"], [])
            self.assertEqual(receipt["size_bytes"], len(data))
            self.assertEqual(receipt["hashes"]["raw_sha256"], hashlib.sha256(data).hexdigest())
            self.assertEqual(
                receipt["hashes"]["canonical_json_sha256"],
                prov.canonical_json_sha256(discrete_doc()),
            )
            self.assertEqual(
                receipt["hashes"]["payload_sha256"],
                prov.canonical_json_sha256(prov.normalize_witness(discrete_doc())),
            )
            self.assertEqual(receipt["witness"]["witness_id"], "selftest-d3-M2-v1")
            self.assertEqual(receipt["witness"]["actual_M"], 2)
            self.assertTrue(receipt["provenance_labels"]["untrusted_self_declared"])
            # Same object, different whitespace/key order: canonical equal, raw differs.
            other = Path(tmp) / "w_reformatted.json"
            text = json.dumps(
                {"points": discrete_doc()["points"], **{k: v for k, v in discrete_doc().items() if k != "points"}},
                separators=(",", ":"),
            )
            write_bytes(other, text.encode("utf-8"))
            receipt2 = prov.witness_receipt(other)
            self.assertNotEqual(
                receipt["hashes"]["raw_sha256"], receipt2["hashes"]["raw_sha256"]
            )
            self.assertEqual(
                receipt["hashes"]["canonical_json_sha256"],
                receipt2["hashes"]["canonical_json_sha256"],
            )
            self.assertEqual(
                receipt["hashes"]["payload_sha256"],
                receipt2["hashes"]["payload_sha256"],
            )

    def test_witness_invalid_json_and_format_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            bad = write_bytes(Path(tmp) / "bad.json", b'{"witness_id": "x", "points": 1.5}')
            receipt = prov.witness_receipt(bad)
            self.assertEqual(receipt["status"], "invalid_json")
            self.assertEqual(receipt["format_errors"], ["JSON floating-point literal rejected in strict mode: '1.5'"])
            malformed = write_bytes(Path(tmp) / "malformed.json", json.dumps(discrete_doc(claimed_M=99)).encode())
            receipt2 = prov.witness_receipt(malformed)
            self.assertEqual(receipt2["status"], "format_error")
            self.assertTrue(any("claimed_M" in e for e in receipt2["format_errors"]))
            # Payload digest is still computed for a format_error document.
            self.assertIsNotNone(receipt2["hashes"]["payload_sha256"])

    def test_verify_witness_entry(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = write_bytes(root / "w.json", json.dumps(discrete_doc()).encode("utf-8"))
            receipt = prov.witness_receipt(path)
            entry = {
                "path": "w.json",
                "name": "main",
                "raw_sha256": receipt["hashes"]["raw_sha256"],
                "canonical_json_sha256": receipt["hashes"]["canonical_json_sha256"],
                "payload_sha256": receipt["hashes"]["payload_sha256"],
                "size_bytes": receipt["size_bytes"],
                "witness_id": "selftest-d3-M2-v1",
                "kind": "discrete_z7",
                "d": 3,
                "claimed_M": 2,
                "actual_M": 2,
            }
            result = prov.verify_witness_entry(root, entry)
            self.assertEqual(result["status"], "match", result)
            self.assertEqual(result["mismatches"], [])
            # Nested hashes container is also accepted.
            nested = {
                "path": "w.json",
                "hashes": {"raw_sha256": receipt["hashes"]["raw_sha256"]},
                "shape": "ignored-in-witness-entry",
            }
            self.assertEqual(prov.verify_witness_entry(root, nested)["status"], "match")
            # Wrong witness_id claim -> mismatch even though hash matches.
            wrong_id = dict(entry, witness_id="different-id")
            res_wrong = prov.verify_witness_entry(root, wrong_id)
            self.assertEqual(res_wrong["status"], "mismatch")
            self.assertEqual(res_wrong["mismatches"][0]["field"], "witness_id")
            # Missing raw hash -> incomplete.
            incomplete = {"path": "w.json", "witness_id": "selftest-d3-M2-v1"}
            res_incomplete = prov.verify_witness_entry(root, incomplete)
            self.assertEqual(res_incomplete["status"], "incomplete")
            self.assertEqual(res_incomplete["missing_claims"], ["raw_sha256"])
            # Tampered metadata bytes: raw + canonical change, payload stays equal.
            write_bytes(path, json.dumps(discrete_doc(notes="changed")).encode("utf-8"))
            res_meta = prov.verify_witness_entry(root, entry)
            self.assertEqual(res_meta["status"], "mismatch")
            meta_fields = {m["field"] for m in res_meta["mismatches"]}
            self.assertIn("raw_sha256", meta_fields)
            self.assertIn("canonical_json_sha256", meta_fields)
            self.assertNotIn("payload_sha256", meta_fields)
            # Tampered mathematical content: all three hashes and size mismatch.
            write_bytes(
                path,
                json.dumps(discrete_doc(points=[[0, 0, 0], [2, 2, 3]])).encode("utf-8"),
            )
            res_tampered = prov.verify_witness_entry(root, entry)
            self.assertEqual(res_tampered["status"], "mismatch")
            fields = {m["field"] for m in res_tampered["mismatches"]}
            self.assertIn("raw_sha256", fields)
            self.assertIn("canonical_json_sha256", fields)
            self.assertIn("payload_sha256", fields)

    def test_verify_witness_entries_overall(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            a = write_bytes(root / "a.json", json.dumps(discrete_doc()).encode("utf-8"))
            b = write_bytes(root / "b.json", json.dumps(discrete_doc(witness_id="b")).encode("utf-8"))
            r_a = prov.witness_receipt(a)
            entries = [
                {"path": "a.json", "raw_sha256": r_a["hashes"]["raw_sha256"]},
                {"path": "b.json", "raw_sha256": "0" * 64},
            ]
            result = prov.verify_witness_entries(root, entries)
            self.assertEqual(result["overall"], "fail")
            self.assertEqual(result["counts"]["match"], 1)
            self.assertEqual(result["counts"]["mismatch"], 1)
            self.assertEqual(prov.verify_witness_entries(root, [])["overall"], "empty")
            # b.json is a valid file (format ok); its raw claim is simply wrong.
            self.assertEqual(prov.witness_receipt(b)["status"], "ok")

    def test_verify_witness_entry_paths_and_invalid(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Path traversal and absolute path are rejected.
            res = prov.verify_witness_entry(root, {"path": "../outside.json", "raw_sha256": "0" * 64})
            self.assertEqual(res["status"], "rejected")
            res_abs = prov.verify_witness_entry(root, {"path": "/etc/hosts", "raw_sha256": "0" * 64})
            self.assertEqual(res_abs["status"], "rejected")
            # Missing file -> error, no crash.
            res_missing = prov.verify_witness_entry(root, {"path": "nope.json", "raw_sha256": "0" * 64})
            self.assertEqual(res_missing["status"], "error")
            # Structurally invalid witness cannot "match" even with matching raw hash.
            bad = write_bytes(root / "bad.json", json.dumps(discrete_doc(claimed_M=5)).encode())
            raw = prov.raw_sha256(bad)
            res_bad = prov.verify_witness_entry(root, {"path": "bad.json", "raw_sha256": raw})
            self.assertEqual(res_bad["status"], "invalid_witness")
            self.assertTrue(res_bad["format_errors"])


class TestPathSafety(unittest.TestCase):
    def test_rejections_and_symlinks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "root"
            outside = Path(tmp) / "outside.txt"
            root.mkdir()
            outside.write_text("secret", encoding="utf-8")
            inner = root / "inner.txt"
            inner.write_text("ok", encoding="utf-8")
            (root / "link_out").symlink_to(outside)
            (root / "link_in").symlink_to(inner)
            (root / "dir").mkdir()
            resolved = prov.resolve_artifact_path(root, "inner.txt")
            self.assertEqual(resolved["resolved_path"], inner.resolve())
            self.assertFalse(resolved["symlink_in_requested_path"])
            resolved_link = prov.resolve_artifact_path(root, "link_in")
            self.assertEqual(resolved_link["resolved_path"], inner.resolve())
            self.assertTrue(resolved_link["symlink_in_requested_path"])
            for bad in ("../outside.txt", str(outside), "link_out", "dir", "", "a\x00b"):
                with self.assertRaises((prov.PathSafetyError, FileNotFoundError), msg=repr(bad)):
                    prov.resolve_artifact_path(root, bad)
            with self.assertRaises(FileNotFoundError):
                prov.resolve_artifact_path(root, "missing.txt")
            with self.assertRaises(prov.PathSafetyError):
                prov.resolve_artifact_path(root, "link_out")


class TestArrayReceipts(unittest.TestCase):
    def test_npy_receipt(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            array = np.arange(24, dtype="<f8").reshape(2, 3, 4)
            path = root / "a.npy"
            np.save(path, array)
            receipt = prov.array_receipt(path)
            self.assertEqual(receipt["kind"], "npy")
            self.assertEqual(receipt["shape"], [2, 3, 4])
            self.assertEqual(receipt["dtype"], "<f8")
            self.assertEqual(receipt["dtype_name"], "float64")
            self.assertEqual(receipt["dtype_descr"], [["", "<f8"]])
            self.assertFalse(receipt["fortran_order"])
            self.assertEqual(receipt["trailing_bytes"], 0)
            self.assertEqual(receipt["anomalies"], [])
            self.assertEqual(receipt["size_bytes"], path.stat().st_size)
            self.assertEqual(receipt["sha256"], hashlib.sha256(path.read_bytes()).hexdigest())
            self.assertEqual(receipt["sha256_prefix16"], receipt["sha256"][:16])
            # Deterministic across repeated reads and copied files.
            copy = root / "copy.npy"
            copy.write_bytes(path.read_bytes())
            self.assertEqual(prov.array_receipt(copy)["content_sha256"], receipt["content_sha256"])
            self.assertEqual(prov.array_receipt(copy)["sha256"], receipt["sha256"])

    def test_fortran_layout_raw_differs_content_matches(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            array = np.arange(24, dtype="<f8").reshape(2, 3, 4)
            c_path = root / "c.npy"
            f_path = root / "f.npy"
            np.save(c_path, array)
            np.save(f_path, np.asfortranarray(array))
            c_receipt = prov.array_receipt(c_path)
            f_receipt = prov.array_receipt(f_path)
            self.assertFalse(c_receipt["fortran_order"])
            self.assertTrue(f_receipt["fortran_order"])
            self.assertNotEqual(c_receipt["sha256"], f_receipt["sha256"])
            self.assertEqual(c_receipt["content_sha256"], f_receipt["content_sha256"])

    def test_npz_receipt_and_members_digest(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            a = np.arange(6, dtype="<f8").reshape(2, 3)
            b = np.array([1, 2, 3], dtype="<i4")
            plain = root / "plain.npz"
            compressed = root / "compressed.npz"
            np.savez(plain, w=a, z=b)
            np.savez_compressed(compressed, w=a, z=b)
            r1 = prov.array_receipt(plain)
            r2 = prov.array_receipt(compressed)
            self.assertEqual(r1["kind"], "npz")
            self.assertEqual([m["name"] for m in r1["members"]], ["w.npy", "z.npy"])
            self.assertEqual(r1["members"][0]["shape"], [2, 3])
            self.assertEqual(r1["members"][0]["dtype"], "<f8")
            self.assertEqual(r1["members"][1]["dtype"], "<i4")
            self.assertEqual(r1["members_sha256"], r2["members_sha256"])
            self.assertNotEqual(r1["sha256"], r2["sha256"])
            self.assertEqual(r1["size_bytes"], plain.stat().st_size)
            self.assertEqual(r1["sha256"], hashlib.sha256(plain.read_bytes()).hexdigest())

    def test_verify_array_entry_match(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "effects.npy"
            np.save(path, np.arange(12, dtype="<f8").reshape(3, 4))
            receipt = prov.array_receipt(path)
            entry = {
                "path": "effects.npy",
                "sha256": receipt["sha256"],
                "content_sha256": receipt["content_sha256"],
                "size_bytes": receipt["size_bytes"],
                "shape": receipt["shape"],
                "dtype": receipt["dtype"],
                "dtype_descr": receipt["dtype_descr"],
                "fortran_order": receipt["fortran_order"],
            }
            result = prov.verify_array_entry(root, entry)
            self.assertEqual(result["status"], "match", result)
            self.assertEqual(result["mismatches"], [])
            self.assertEqual(result["missing_claims"], [])
            # raw_sha256 alias is accepted and must equal the same digest.
            alias = {
                "path": "effects.npy",
                "raw_sha256": receipt["sha256"],
                "shape": receipt["shape"],
                "dtype": receipt["dtype"],
            }
            self.assertEqual(prov.verify_array_entry(root, alias)["status"], "match")
            # Conflicting alias claims are a mismatch.
            conflict = dict(alias, sha256="0" * 64)
            self.assertEqual(prov.verify_array_entry(root, conflict)["status"], "mismatch")
            # Missing required shape/dtype -> incomplete even if hash matches.
            incomplete = {"path": "effects.npy", "sha256": receipt["sha256"]}
            res_inc = prov.verify_array_entry(root, incomplete)
            self.assertEqual(res_inc["status"], "incomplete")
            self.assertEqual(sorted(res_inc["missing_claims"]), ["dtype", "shape"])

    def test_tampered_array_and_stale_metadata_detected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "w.npy"
            array = np.arange(24, dtype="<f8").reshape(2, 3, 4)
            np.save(path, array)
            receipt = prov.array_receipt(path)
            entry = {
                "path": "w.npy",
                "sha256": receipt["sha256"],
                "content_sha256": receipt["content_sha256"],
                "shape": receipt["shape"],
                "dtype": receipt["dtype"],
                "size_bytes": receipt["size_bytes"],
            }
            # Tamper one value in place; replay same claims.
            tampered = array.copy()
            tampered[0, 0, 0] = -999.0
            np.save(path, tampered)
            res = prov.verify_array_entry(root, entry)
            self.assertEqual(res["status"], "mismatch")
            fields = {m["field"] for m in res["mismatches"]}
            self.assertIn("sha256", fields)
            self.assertIn("content_sha256", fields)
            # Even if the attacker updates both hashes, a stale shape is caught.
            new_receipt = prov.array_receipt(path)
            stale = dict(
                entry,
                sha256=new_receipt["sha256"],
                content_sha256=new_receipt["content_sha256"],
                shape=[3, 2, 4],
            )
            res2 = prov.verify_array_entry(root, stale)
            self.assertEqual(res2["status"], "mismatch")
            self.assertEqual([m["field"] for m in res2["mismatches"]], ["shape"])
            # A prefix-only claimed hash does not match the full 64-hex digest.
            prefix_entry = dict(entry, sha256=receipt["sha256"][:16])
            self.assertEqual(prov.verify_array_entry(root, prefix_entry)["status"], "mismatch")

    def test_corrupt_truncated_unsupported_and_traversal(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "root"
            root.mkdir()
            path = root / "a.npy"
            np.save(path, np.arange(4, dtype="<f8"))
            good = path.read_bytes()
            # Truncated .npy: structured error, no exception escape.
            truncated = root / "truncated.npy"
            truncated.write_bytes(good[:20])
            res = prov.verify_array_entry(
                root, {"path": "truncated.npy", "sha256": "0" * 64, "shape": [4], "dtype": "<f8"}
            )
            self.assertEqual(res["status"], "error")
            self.assertIn("error", res)
            # Not an .npy at all.
            garbage = root / "garbage.npy"
            garbage.write_bytes(b"not a numpy file")
            res_g = prov.verify_array_entry(
                root, {"path": "garbage.npy", "sha256": "0" * 64, "shape": [4], "dtype": "<f8"}
            )
            self.assertEqual(res_g["status"], "error")
            # Unsupported suffix.
            other = root / "a.bin"
            other.write_bytes(good)
            res_s = prov.verify_array_entry(
                root, {"path": "a.bin", "sha256": "0" * 64, "shape": [4], "dtype": "<f8"}
            )
            self.assertEqual(res_s["status"], "error")
            # Traversal / absolute leave the manifest root.
            res_t = prov.verify_array_entry(
                root, {"path": "../a.npy", "sha256": "0" * 64, "shape": [4], "dtype": "<f8"}
            )
            self.assertEqual(res_t["status"], "rejected")
            res_a = prov.verify_array_entry(
                root, {"path": "/etc/hosts", "sha256": "0" * 64, "shape": [4], "dtype": "<f8"}
            )
            self.assertEqual(res_a["status"], "rejected")
            # Symlink escaping root is rejected.
            outside = Path(tmp) / "outside.npy"
            outside.write_bytes(good)
            (root / "link.npy").symlink_to(outside)
            res_l = prov.verify_array_entry(
                root, {"path": "link.npy", "sha256": "0" * 64, "shape": [4], "dtype": "<f8"}
            )
            self.assertEqual(res_l["status"], "rejected")

    def test_trailing_bytes_flagged(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "a.npy"
            np.save(path, np.arange(4, dtype="<f8"))
            good = path.read_bytes()
            original = prov.array_receipt(path)
            appended = root / "appended.npy"
            appended.write_bytes(good + b"JUNK")
            receipt = prov.array_receipt(appended)
            self.assertEqual(receipt["trailing_bytes"], 4)
            self.assertTrue(receipt["anomalies"])
            self.assertEqual(receipt["content_sha256"], original["content_sha256"])
            entry = {
                "path": "appended.npy",
                "sha256": receipt["sha256"],
                "shape": receipt["shape"],
                "dtype": receipt["dtype"],
            }
            res = prov.verify_array_entry(root, entry)
            self.assertEqual(res["status"], "mismatch")
            self.assertTrue(any(m["field"] == "anomalies" for m in res["mismatches"]))

    def test_object_array_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "object.npy"
            np.save(path, np.array([{"a": 1}], dtype=object))
            with self.assertRaises(prov.ArrayFormatError):
                prov.array_receipt(path)
            res = prov.verify_array_entry(
                root, {"path": "object.npy", "sha256": "0" * 64, "shape": [1], "dtype": "|O"}
            )
            self.assertEqual(res["status"], "error")

    def test_npz_members_claim_and_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "bundle.npz"
            np.savez(path, alpha=np.arange(4, dtype="<f8"), beta=np.arange(6, dtype="<i8").reshape(2, 3))
            receipt = prov.array_receipt(path)
            members = [
                {
                    "name": m["name"],
                    "sha256": m["sha256"],
                    "shape": m["shape"],
                    "dtype": m["dtype"],
                }
                for m in receipt["members"]
            ]
            entry = {
                "path": "bundle.npz",
                "sha256": receipt["sha256"],
                "members_sha256": receipt["members_sha256"],
                "members": members,
            }
            result = prov.verify_array_entry(root, entry)
            # .npz requires raw sha256 + members_sha256; per-member entries are checked.
            self.assertEqual(result["status"], "match", result)
            self.assertEqual(result["mismatches"], [])
            self.assertTrue(all(c["ok"] for c in result["checks"]))
            # Dropping members_sha256 leaves the .npz claim incomplete.
            no_members_digest = {k: v for k, v in entry.items() if k != "members_sha256"}
            res_incomplete = prov.verify_array_entry(root, no_members_digest)
            self.assertEqual(res_incomplete["status"], "incomplete")
            self.assertEqual(res_incomplete["missing_claims"], ["members_sha256"])
            # Tamper one member shape claim -> mismatch.
            bad_members = [dict(m) for m in members]
            bad_members[0]["shape"] = [999]
            res_bad = prov.verify_array_entry(root, dict(entry, members=bad_members))
            self.assertEqual(res_bad["status"], "mismatch")
            self.assertTrue(
                any(m["field"].startswith("members[alpha.npy].shape") for m in res_bad["mismatches"])
            )
            # Unclaimed member in archive -> incomplete flag.
            res_partial = prov.verify_array_entry(
                root, dict(entry, members=members[:1])
            )
            self.assertEqual(res_partial["status"], "incomplete")
            self.assertEqual(len(res_partial["unclaimed_members"]), 1)

    def test_verify_array_entries_overall(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            paths = []
            for name in ("a.npy", "b.npy"):
                path = root / name
                np.save(path, np.arange(4, dtype="<f8"))
                paths.append(path)
            r = prov.array_receipt(paths[0])
            entries = [
                {"path": "a.npy", "sha256": r["sha256"], "shape": r["shape"], "dtype": r["dtype"]},
                {"path": "b.npy", "sha256": "0" * 64, "shape": r["shape"], "dtype": r["dtype"]},
            ]
            result = prov.verify_array_entries(root, entries)
            self.assertEqual(result["overall"], "fail")
            self.assertEqual(result["counts"]["match"], 1)
            self.assertEqual(result["counts"]["mismatch"], 1)
            empty = prov.verify_array_entries(root, [])
            self.assertEqual(empty["overall"], "empty")


class TestCLIAndSeedReport(unittest.TestCase):
    def test_witness_cli_on_template(self):
        template = HERE.parents[4] / "templates" / "discrete_witness.json"
        self.assertTrue(template.is_file(), template)
        env = dict(os.environ, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1")
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(HERE / "provenance.py"), "witness", str(template)],
            capture_output=True,
            text=True,
            env=env,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        receipt = json.loads(proc.stdout)
        self.assertEqual(receipt["status"], "ok")
        self.assertEqual(receipt["hashes"]["raw_sha256"], prov.raw_sha256(template))

    def test_array_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "a.npy"
            np.save(path, np.arange(4, dtype="<f8"))
            env = dict(os.environ, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1")
            proc = subprocess.run(
                [sys.executable, "-B", "-W", "error", str(HERE / "provenance.py"), "array", str(path)],
                capture_output=True,
                text=True,
                env=env,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            receipt = json.loads(proc.stdout)
            self.assertEqual(receipt["kind"], "npy")
            self.assertEqual(receipt["shape"], [4])
            self.assertEqual(receipt["sha256"], hashlib.sha256(path.read_bytes()).hexdigest())

    def test_seed_report_script_passes(self):
        with tempfile.TemporaryDirectory() as tmp:
            out_json = Path(tmp) / "seeds.json"
            out_md = Path(tmp) / "seeds.md"
            env = dict(os.environ, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1")
            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    "-W",
                    "error",
                    str(HERE / "seed_hash_report.py"),
                    "--out",
                    str(out_json),
                    "--md",
                    str(out_md),
                ],
                capture_output=True,
                text=True,
                env=env,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            report = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertTrue(report["all_seed_checks_pass"])
            self.assertEqual(len(report["seeds"]), 5)
            self.assertTrue(out_md.is_file() and out_md.stat().st_size > 0)
            # No bytecode cache was created in the agent directory.
            self.assertFalse((HERE / "__pycache__").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
