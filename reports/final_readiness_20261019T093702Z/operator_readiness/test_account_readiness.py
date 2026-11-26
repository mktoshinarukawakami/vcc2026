import copy
import json
import unittest

from account_readiness_check import TEAM_ID, TEAM_NAME, evaluate


class AccountReadinessTests(unittest.TestCase):
    def payload(self):
        return {"cached": False, "identity": {"team_id": TEAM_ID, "team_name": TEAM_NAME,
                "can_submit": True, "blockers": []}}

    def test_fresh_correct_identity_passes_without_authorizing_submission(self):
        result = evaluate(self.payload())
        self.assertEqual(result["identity_status"], "PASS")
        self.assertFalse(result["final_submission_authorized"])
        self.assertFalse(result["backup_operator_resolved_by_this_check"])

    def test_cached_identity_stops(self):
        p = self.payload(); p["cached"] = True
        self.assertEqual(evaluate(p)["identity_status"], "STOP_FOR_ACCOUNT_REVIEW")

    def test_wrong_team_stops(self):
        p = self.payload(); p["identity"]["team_id"] = "different-team"
        self.assertFalse(evaluate(p)["checks"]["expected_team_id"])

    def test_missing_fields_and_non_boolean_permission_stop(self):
        for value in ({}, None, [], {"identity": {}}, {"cached": False, "identity": {"can_submit": "true"}}):
            with self.subTest(value=value):
                self.assertEqual(evaluate(value)["identity_status"], "STOP_FOR_ACCOUNT_REVIEW")

    def test_denied_or_blocked_identity_stops(self):
        for key, value in (("can_submit", False), ("blockers", ["pending"]), ("blockers", None)):
            p = self.payload(); p["identity"][key] = value
            with self.subTest(key=key, value=value):
                self.assertEqual(evaluate(p)["identity_status"], "STOP_FOR_ACCOUNT_REVIEW")

    def test_untrusted_private_fields_are_not_echoed(self):
        p = self.payload()
        p.update(token_source="PRIVATE_SOURCE", token="PRIVATE_TOKEN")
        p["identity"].update(email="PRIVATE_EMAIL", name="PRIVATE_NAME")
        before = copy.deepcopy(p)
        text = json.dumps(evaluate(p))
        self.assertNotIn("PRIVATE_", text)
        self.assertEqual(p, before)


if __name__ == "__main__":
    unittest.main()
