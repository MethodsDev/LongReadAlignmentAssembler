#!/usr/bin/env python3
"""debug_log_level: under --debug, DEBUG (default) keeps decision-level messages and
drops the per-read ones, which log at TRACE; TRACE logs everything."""

import importlib.machinery
import importlib.util
import logging
import os

import pytest

import LRAA_Globals


def _load_lraa_script():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    loader = importlib.machinery.SourceFileLoader("lraa_script_debug_level", os.path.join(here, "LRAA"))
    spec = importlib.util.spec_from_loader(loader.name, loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


def test_trace_is_below_debug():
    assert LRAA_Globals.TRACE < logging.DEBUG
    assert logging.getLevelName(LRAA_Globals.TRACE) == "TRACE"


@pytest.mark.parametrize("value,level", [("DEBUG", logging.DEBUG), ("trace", LRAA_Globals.TRACE)])
def test_debug_log_level_choice(monkeypatch, value, level):
    lraa = _load_lraa_script()
    monkeypatch.setitem(LRAA_Globals.config, "debug_log_level", value)
    assert lraa._debug_log_level() == level


def test_debug_log_level_default_is_debug():
    assert LRAA_Globals.config["debug_log_level"] == "DEBUG"


def test_debug_log_level_rejects_other_values(monkeypatch):
    lraa = _load_lraa_script()
    monkeypatch.setitem(LRAA_Globals.config, "debug_log_level", "INFO")
    with pytest.raises(ValueError):
        lraa._debug_log_level()
