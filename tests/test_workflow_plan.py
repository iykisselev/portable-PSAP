"""Workflow-plan coverage for the partitioned-null configuration contract."""

from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import sys
import unittest

import yaml


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "lib" / "python"))

from workflow_plan import WorkflowPlanError, build_workflow_plan  # noqa: E402


def merged_generate_config() -> dict:
    base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    fixture = yaml.safe_load(
        (ROOT / "tests" / "null_distribution" / "generate.run.yaml").read_text()
    )
    for key, value in fixture.items():
        if isinstance(value, dict) and isinstance(base.get(key), dict):
            base[key].update(value)
        else:
            base[key] = value
    return base


def merged_full_config(aggregation: dict | None = None) -> dict:
    """The two-partition (cds, intronic) full-mode fixture."""

    def merge(base: dict, override: dict) -> dict:
        return base | {
            key: merge(base[key], value)
            if isinstance(value, dict) and isinstance(base.get(key), dict)
            else value
            for key, value in override.items()
        }

    base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    fixture = ROOT / "tests" / "null_distribution" / "full_acat.run.yaml"
    config = merge(base, yaml.safe_load(fixture.read_text()))
    if aggregation is not None:
        config["report"]["partition_aggregation"] = aggregation
    return config


class PartitionAggregationTests(unittest.TestCase):
    def test_equal_weights_are_the_default(self) -> None:
        report = build_workflow_plan(merged_full_config()).report
        self.assertIsNone(report.partition_weights)
        self.assertIsNone(report.acat_input_cap)

    def test_weights_follow_the_bundle_order(self) -> None:
        weights = {"intronic": 0.05, "cds": 0.95}
        report = build_workflow_plan(merged_full_config({"weights": weights})).report
        self.assertEqual((0.95, 0.05), report.partition_weights)
        self.assertEqual(0.99, report.acat_input_cap)
        report = build_workflow_plan(
            merged_full_config({"weights": weights, "input_cap": 0.9})
        ).report
        self.assertEqual(0.9, report.acat_input_cap)

    def test_invalid_settings_are_rejected(self) -> None:
        both = {"cds": 0.9, "intronic": 0.1}
        for settings in (
            {},
            {"weights": {"cds": 1}},
            {"weights": both | {"regulatory": 0.1}},
            {"weights": both | {"cds": 0}},
            {"weights": both | {"cds": float("inf")}},
            {"weights": both, "input_cap": 1},
            {"weights": both, "cap": 0.9},
        ):
            with self.subTest(settings), self.assertRaises(WorkflowPlanError):
                build_workflow_plan(merged_full_config(settings))


class WorkflowPlanTests(unittest.TestCase):
    def test_generation_preserves_configured_partition_order(self) -> None:
        plan = build_workflow_plan(merged_generate_config())
        self.assertEqual(
            ("cds",),
            tuple(
                partition.identifier
                for partition in plan.generation.testing_unit_partitions
            ),
        )

    def test_partition_ids_reject_filename_ambiguous_dots(self) -> None:
        config = merged_generate_config()
        config["generation"]["testing_unit_partitions"][0]["id"] = "cds.part"
        with self.assertRaisesRegex(WorkflowPlanError, "partition"):
            build_workflow_plan(config)

    def test_apply_rejects_removed_external_lookup_form(self) -> None:
        config = merged_generate_config()
        config["workflow"] = {"mode": "apply"}
        config["bindings"] = {"reference": {"lookup_source": {"type": "external"}}}
        config.pop("generation", None)
        with self.assertRaisesRegex(WorkflowPlanError, "bundle"):
            build_workflow_plan(config)

    def test_duplicate_partition_identity_is_rejected(self) -> None:
        config = merged_generate_config()
        duplicate = deepcopy(config["generation"]["testing_unit_partitions"][0])
        config["generation"]["testing_unit_partitions"].append(duplicate)
        with self.assertRaisesRegex(WorkflowPlanError, "duplicate"):
            build_workflow_plan(config)


if __name__ == "__main__":
    unittest.main()
