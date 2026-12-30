"""StreamingQuant.ReadPathCache: a repeated alignment shape reuses its path, and nothing
that changes a path is missing from the key."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import LRAA_Globals  # noqa: E402
import StreamingQuant  # noqa: E402


class _Mapper:
    def __init__(self):
        self.calls = []

    def _map_read_to_graph(self, segments, **kw):
        assert kw["snap_nearby_boundary_features"] is True
        self.calls.append((segments, kw["left_soft_clipping"], kw["right_soft_clipping"]))
        return None if segments[0][0] == 999 else ["E:%d" % len(self.calls)]


def test_a_repeated_shape_is_mapped_once():
    cache, m = StreamingQuant.ReadPathCache(), _Mapper()
    a = cache.path_of(m, [[1, 50], [100, 150]], 0, 0)
    assert cache.path_of(m, [[1, 50], [100, 150]], 0, 0) == a
    assert len(m.calls) == 1


def test_a_shape_with_no_path_is_remembered_as_such():
    cache, m = StreamingQuant.ReadPathCache(), _Mapper()
    assert cache.path_of(m, [[999, 1050]], 0, 0) is None
    assert cache.path_of(m, [[999, 1050]], 0, 0) is None
    assert len(m.calls) == 1


def test_segments_and_clips_that_matter_are_told_apart(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "max_soft_clip_at_TSS", 0)
    monkeypatch.setitem(LRAA_Globals.config, "max_soft_clip_at_PolyA", 3)
    cache, m = StreamingQuant.ReadPathCache(), _Mapper()
    shapes = [([[1, 50]], 0, 0), ([[1, 51]], 0, 0), ([[1, 20], [30, 50]], 0, 0),
              ([[1, 50]], 1, 0), ([[1, 50]], 3, 0), ([[1, 50]], 4, 0), ([[1, 50]], 0, 1),
              ([[1, 50]], None, 0)]
    assert len({tuple(cache.path_of(m, *s)) for s in shapes}) == len(shapes)
    # past both limits a clip's length no longer matters
    cache.path_of(m, [[1, 50]], 40, 0)
    assert len(m.calls) == len(shapes)


def test_the_cache_is_bounded():
    cache, m = StreamingQuant.ReadPathCache(max_size=10), _Mapper()
    for i in range(1, 101):
        cache.path_of(m, [[i, i + 50]], 0, 0)
        assert len(cache._paths) <= 10
