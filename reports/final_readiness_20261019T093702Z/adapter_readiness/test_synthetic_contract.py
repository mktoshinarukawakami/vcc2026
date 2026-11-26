"""Synthetic metadata contract tests only. No real inputs, data matrices or renders."""
from __future__ import annotations

import copy
import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import synthetic_contract as sc  # noqa: E402

SPEC_SOURCE = Path("/home/user/vcc_mock_rehearsal/src/vcc2026/production/spec.py")


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def ordered_hash(names):
    return digest("\n".join(names).encode())


class FixtureTests(unittest.TestCase):
    def setUp(self):
        # All test writes stay in this assigned new directory.
        self.temp = tempfile.TemporaryDirectory(prefix="synthetic_case_", dir=HERE)
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        genes = ["SYN_G3", "SYN_G1", "SYN_G2"]
        self.write_json("axis.fixture.json", genes)
        for name in ["control-u.fixture.json", "control-v.fixture.json"]:
            self.write_json(name, dict(schema=sc.CONTROL_SCHEMA, genes=genes, is_control=True, n_cells=1600))
        targets = [["SYN_T8", "SYN_T2"], ["SYN_T9", "SYN_T2", "SYN_T1"]]
        contexts = []
        for cid, name, target_list in zip(["ctx_omega", "ctx_sigma"], ["control-u.fixture.json", "control-v.fixture.json"], targets):
            contexts.append(dict(context_id=cid, control_file=name, control_sha256=self.file_hash(name),
                                 targets=target_list, target_list_sha256=ordered_hash(target_list), output_cells=400))
        self.payload = dict(schema=sc.SCHEMA, scope="SYNTHETIC_ONLY", genes=genes, gene_axis_sha256=ordered_hash(genes),
                            axis_file="axis.fixture.json", axis_file_sha256=self.file_hash("axis.fixture.json"), contexts=contexts,
                            source_input_hashes={name: self.file_hash(name) for name in ["axis.fixture.json", "control-u.fixture.json", "control-v.fixture.json"]})

    def write_json(self, name, value):
        (self.root / name).write_text(json.dumps(value), encoding="utf-8")

    def file_hash(self, name):
        return digest((self.root / name).read_bytes())

    def validate(self, payload=None):
        self.write_json("description.fixture.json", self.payload if payload is None else payload)
        return sc.validate_fixture("description.fixture.json", self.root, SPEC_SOURCE)

    def assert_stop(self, code, payload=None):
        with self.assertRaises(sc.ContractStop) as caught:
            self.validate(payload)
        self.assertEqual(caught.exception.code, code)
        self.assertTrue(caught.exception.location)

    def rehash_control(self, index):
        c = self.payload["contexts"][index]
        c["control_sha256"] = self.file_hash(c["control_file"])
        self.payload["source_input_hashes"][c["control_file"]] = c["control_sha256"]

    def test_actual_normalized_contract_is_reused_and_sealed(self):
        result = self.validate()
        self.assertEqual(type(result.spec).__name__, "NormalizedSubmissionSpec")
        self.assertEqual(result.contract.structural_problems(result.spec), [])
        self.assertEqual(result.spec.spec_sha256, result.spec.compute_sha256())
        self.assertEqual(result.spec.profile["seed_policy"], "keyed_v1")
        self.assertEqual(result.spec.profile["neighbor_policy"], "uniform_cis_cap_v1")
        self.assertEqual(result.spec.profile["m_initial"], {})

    def test_context_specific_ordered_lists_do_not_union_or_sort(self):
        result = self.validate()
        self.assertEqual(result.spec.context_ids, ["ctx_omega", "ctx_sigma"])
        self.assertEqual(result.spec.contexts[0].targets, ["SYN_T8", "SYN_T2"])
        self.assertEqual(result.spec.contexts[1].targets, ["SYN_T9", "SYN_T2", "SYN_T1"])
        self.assertNotIn("SYN_T9", result.spec.contexts[0].targets)
        self.assertEqual(result.spec.genes, ["SYN_G3", "SYN_G1", "SYN_G2"])

    def test_context_order_change_preserved_and_bound_to_spec_hash(self):
        original = self.validate()
        self.payload["contexts"].reverse()
        changed = self.validate()
        self.assertEqual(changed.spec.context_ids, ["ctx_sigma", "ctx_omega"])
        self.assertNotEqual(original.spec.spec_sha256, changed.spec.spec_sha256)

    def test_target_order_change_preserved_and_hash_changes(self):
        original = self.validate()
        c = self.payload["contexts"][0]
        c["targets"].reverse()
        c["target_list_sha256"] = ordered_hash(c["targets"])
        changed = self.validate()
        self.assertEqual(changed.spec.contexts[0].targets, ["SYN_T2", "SYN_T8"])
        self.assertNotEqual(original.spec.spec_sha256, changed.spec.spec_sha256)

    def test_variable_cells_parse_exactly_and_render_count_gate_stops(self):
        self.payload["contexts"][0]["output_cells"] = {"SYN_T8": 384, "SYN_T2": 512}
        self.payload["contexts"][1]["output_cells"] = 400
        result = self.validate()
        self.assertEqual(result.spec.contexts[0].output_cells, {"SYN_T8": 384, "SYN_T2": 512})
        self.assertEqual(result.report()["render_count_gate"], "STOP_NONCANONICAL_OUTPUT_CELL_COUNT")
        with self.assertRaises(sc.ContractStop) as caught:
            result.require_canonical_counts()
        self.assertEqual(caught.exception.code, "STOP_NONCANONICAL_OUTPUT_CELL_COUNT")
        self.assertEqual(result.spec.contexts[0].output_cells["SYN_T8"], 384)

    def test_canonical_counts_pass_never_grants_actual_readiness(self):
        result = self.validate()
        result.require_canonical_counts()
        report = result.report()
        self.assertEqual(report["render_count_gate"], "CANONICAL_COUNTS_ONLY_PASS")
        self.assertFalse(report["official_adapter_complete"])
        self.assertFalse(report["render_allowed"])
        self.assertFalse(report["heavy_build_ready"])
        self.assertFalse(report["submit_allowed"])

    def test_unknown_top_level_field_stops(self):
        self.payload["guessed_release_field"] = "x"
        self.assert_stop("UNKNOWN_FIELD")

    def test_unknown_context_field_stops(self):
        self.payload["contexts"][0]["legacy_cpm_cap_contexts"] = {"ctx_omega": True}
        self.assert_stop("UNKNOWN_FIELD")

    def test_unknown_control_metadata_field_stops(self):
        c = self.payload["contexts"][0]
        value = json.loads((self.root / c["control_file"]).read_text())
        value["unknown"] = "x"
        self.write_json(c["control_file"], value)
        self.rehash_control(0)
        self.assert_stop("UNKNOWN_FIELD")

    def test_missing_required_field_stops(self):
        del self.payload["axis_file"]
        self.assert_stop("MISSING_FIELD")

    def test_external_scope_not_accepted(self):
        self.payload["scope"] = "official_final"
        self.assert_stop("SYNTHETIC_SCHEMA_REQUIRED")

    def test_wrong_internal_schema_stops(self):
        self.payload["schema"] = "unknown"
        self.assert_stop("SYNTHETIC_SCHEMA_REQUIRED")

    def test_duplicate_context_stops(self):
        self.payload["contexts"][1]["context_id"] = self.payload["contexts"][0]["context_id"]
        self.assert_stop("DUPLICATE_CONTEXT")

    def test_duplicate_targets_stops(self):
        c = self.payload["contexts"][0]
        c["targets"] = ["SYN_T8", "SYN_T8"]
        c["target_list_sha256"] = ordered_hash(c["targets"])
        self.assert_stop("DUPLICATE_NAME")

    def test_duplicate_genes_stops(self):
        self.payload["genes"] = ["SYN_G1", "SYN_G1"]
        self.assert_stop("DUPLICATE_NAME")

    def test_empty_lists_stops(self):
        for field in ["genes", "contexts"]:
            with self.subTest(field=field):
                payload = copy.deepcopy(self.payload)
                payload[field] = []
                self.assert_stop("NONEMPTY_ORDERED_LIST_REQUIRED" if field == "genes" else "NONEMPTY_CONTEXTS_REQUIRED", payload)

    def test_target_list_hash_mismatch_stops(self):
        self.payload["contexts"][0]["targets"].reverse()
        self.assert_stop("TARGET_LIST_HASH")

    def test_gene_axis_hash_mismatch_stops(self):
        self.payload["genes"].reverse()
        self.assert_stop("GENE_AXIS_HASH")

    def test_axis_file_order_mismatch_stops(self):
        self.write_json("axis.fixture.json", list(reversed(self.payload["genes"])))
        h = self.file_hash("axis.fixture.json")
        self.payload["axis_file_sha256"] = h
        self.payload["source_input_hashes"]["axis.fixture.json"] = h
        self.assert_stop("AXIS_FILE_ORDER")

    def test_control_gene_order_mismatch_stops(self):
        c = self.payload["contexts"][0]
        value = json.loads((self.root / c["control_file"]).read_text())
        value["genes"].reverse()
        self.write_json(c["control_file"], value)
        self.rehash_control(0)
        self.assert_stop("CONTROL_AXIS_ORDER")

    def test_false_control_metadata_stops(self):
        c = self.payload["contexts"][0]
        value = json.loads((self.root / c["control_file"]).read_text())
        value["is_control"] = False
        self.write_json(c["control_file"], value)
        self.rehash_control(0)
        self.assert_stop("SYNTHETIC_CONTROL_REQUIRED")

    def test_control_file_missing_stops(self):
        (self.root / self.payload["contexts"][0]["control_file"]).unlink()
        self.assert_stop("INPUT_MISSING")

    def test_changed_control_bytes_stops(self):
        p = self.root / self.payload["contexts"][0]["control_file"]
        p.write_bytes(p.read_bytes() + b" ")
        self.assert_stop("INPUT_HASH_MISMATCH")

    def test_invalid_hash_syntax_stops(self):
        self.payload["gene_axis_sha256"] = "missing"
        self.assert_stop("SHA256_REQUIRED")

    def test_missing_or_extra_provenance_stops(self):
        for extra in [False, True]:
            with self.subTest(extra=extra):
                payload = copy.deepcopy(self.payload)
                if extra:
                    payload["source_input_hashes"]["unread.fixture.json"] = "0" * 64
                else:
                    del payload["source_input_hashes"]["axis.fixture.json"]
                self.assert_stop("PROVENANCE_FILE_SET", payload)

    def test_conflicting_declared_provenance_stops(self):
        self.payload["source_input_hashes"]["axis.fixture.json"] = "0" * 64
        self.assert_stop("PROVENANCE_HASH_CONFLICT")

    def test_output_map_missing_and_extra_target_stops(self):
        for cells in [{"SYN_T8": 400}, {"SYN_T8": 400, "SYN_T2": 400, "SYN_T9": 400}]:
            with self.subTest(cells=cells):
                payload = copy.deepcopy(self.payload)
                payload["contexts"][0]["output_cells"] = cells
                self.assert_stop("MISSING_FIELD" if len(cells) == 1 else "UNKNOWN_FIELD", payload)

    def test_output_count_bad_types_are_never_coerced(self):
        for value in [True, 400.0, "400", 0, -1, float("nan"), float("inf")]:
            with self.subTest(value=value):
                payload = copy.deepcopy(self.payload)
                payload["contexts"][0]["output_cells"] = {"SYN_T8": value, "SYN_T2": 400}
                self.assert_stop("NONFINITE_JSON" if isinstance(value, float) and value != 400.0 else "POSITIVE_INTEGER_REQUIRED", payload)

    def test_duplicate_json_key_stops(self):
        (self.root / "description.fixture.json").write_text('{"schema":"x","schema":"y"}')
        with self.assertRaises(sc.ContractStop) as caught:
            sc.validate_fixture("description.fixture.json", self.root, SPEC_SOURCE)
        self.assertEqual(caught.exception.code, "DUPLICATE_JSON_FIELD")

    def test_malformed_json_stops(self):
        (self.root / "description.fixture.json").write_text('{bad JSON')
        with self.assertRaises(sc.ContractStop) as caught:
            sc.validate_fixture("description.fixture.json", self.root, SPEC_SOURCE)
        self.assertEqual(caught.exception.code, "JSON_INVALID")

    def test_path_traversal_and_symlink_escape_stop(self):
        payload = copy.deepcopy(self.payload)
        payload["axis_file"] = "../axis.fixture.json"
        payload["source_input_hashes"] = {"../axis.fixture.json": payload["axis_file_sha256"], **{c["control_file"]: c["control_sha256"] for c in payload["contexts"]}}
        self.assert_stop("INPUT_PATH_ESCAPE", payload)
        (self.root / "outside.fixture.json").symlink_to(HERE / "synthetic_contract.py")
        payload["axis_file"] = "outside.fixture.json"
        payload["source_input_hashes"] = {"outside.fixture.json": payload["axis_file_sha256"], **{c["control_file"]: c["control_sha256"] for c in payload["contexts"]}}
        self.assert_stop("INPUT_PATH_ESCAPE", payload)

    def test_large_fixture_refused_before_full_read(self):
        with (self.root / "description.fixture.json").open("wb") as stream:
            stream.seek(sc.MAX_FIXTURE_BYTES)
            stream.write(b"x")
        with self.assertRaises(sc.ContractStop) as caught:
            sc.validate_fixture("description.fixture.json", self.root, SPEC_SOURCE)
        self.assertEqual(caught.exception.code, "FIXTURE_SIZE_LIMIT")

    def test_all_read_input_hashes_and_descriptor_identity_retained(self):
        result = self.validate()
        expected_files = {"description.fixture.json", "axis.fixture.json", "control-u.fixture.json", "control-v.fixture.json"}
        self.assertEqual(set(result.report()["input_receipts"]), expected_files)
        self.assertEqual(set(result.spec.source_input_hashes), expected_files)
        for name, digest_value in result.spec.source_input_hashes.items():
            self.assertEqual(digest_value, self.file_hash(name))

    def test_wrong_source_contract_hash_stops_before_execution(self):
        with self.assertRaises(sc.ContractStop) as caught:
            sc.load_spec_contract(SPEC_SOURCE, "0" * 64)
        self.assertEqual(caught.exception.code, "SPEC_SOURCE_HASH")

    def test_spec_mutation_after_seal_detected(self):
        result = self.validate()
        result.spec.contexts[0].output_cells["SYN_T8"] = 384
        with self.assertRaises(sc.ContractStop) as caught:
            result.report()
        self.assertEqual(caught.exception.code, "NORMALIZED_SPEC_INVALID")

    def test_identical_fixture_bytes_give_identical_spec_identity(self):
        first = self.validate()
        second = self.validate()
        self.assertEqual(first.spec.spec_sha256, second.spec.spec_sha256)
        self.assertEqual(first.report(), second.report())

    def test_malformed_axis_path_type_has_typed_stop(self):
        for bad in [None, True, 7, [], {}]:
            with self.subTest(bad=bad):
                payload = copy.deepcopy(self.payload)
                payload["axis_file"] = bad
                self.assert_stop("NAME_REQUIRED", payload)

    def test_missing_production_contract_has_typed_stop(self):
        with self.assertRaises(sc.ContractStop) as caught:
            sc.load_spec_contract(self.root / "missing_spec.py")
        self.assertEqual(caught.exception.code, "SPEC_SOURCE_READ_ERROR")


if __name__ == "__main__":
    unittest.main(verbosity=2)
