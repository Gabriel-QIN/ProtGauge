"""
Tests for SASA caching mechanism in EvaluationContext.

Verifies:
- Cache hit/miss behavior
- Cache consistency across calls
- Different structures have different caches
- Cache clearing works correctly
"""
import pytest
import numpy as np
from unittest.mock import Mock, patch
import time

from protgauge.core.context import EvaluationContext


class MockStructure:
    """Mock structure for testing (identity-based hashing)."""
    def __init__(self, name):
        self.name = name
    
    def get_models(self):
        return [Mock()]


@pytest.fixture(autouse=True)
def clear_sasa_cache():
    """Clear class-level SASA cache before each test."""
    EvaluationContext._sasa_cache.clear()
    yield
    EvaluationContext._sasa_cache.clear()


class TestSASACacheBasic:
    """Test basic cache operations."""
    
    def test_cache_set_and_get(self):
        """Test storing and retrieving SASA data."""
        ctx = EvaluationContext(sample_id="test", structure=MockStructure("struct1"))
        
        sasa_data = {"A-10": 100.0, "A-20": 150.0}
        ctx.cache_sasa(sasa_data)
        
        retrieved = ctx.get_cached_sasa()
        assert retrieved == sasa_data
    
    def test_cache_total_sasa(self):
        """Test storing and retrieving total SASA."""
        ctx = EvaluationContext(sample_id="test", structure=MockStructure("struct1"))
        
        total = 500.0
        ctx.cache_sasa_per_residue(total)
        
        retrieved = ctx.get_cached_sasa_total()
        assert retrieved == total
    
    def test_cache_residue_lookup(self):
        """Test retrieving specific residue SASA."""
        ctx = EvaluationContext(sample_id="test", structure=MockStructure("struct1"))
        
        sasa_data = {"A-10": 100.0, "A-20": 150.0, "B-5": 120.0}
        ctx.cache_sasa(sasa_data)
        
        assert ctx.get_cached_sasa("A-10") == 100.0
        assert ctx.get_cached_sasa("B-5") == 120.0
        assert ctx.get_cached_sasa("missing") is None
    
    def test_cache_miss_returns_none(self):
        """Test that uncached queries return None."""
        ctx = EvaluationContext(sample_id="test", structure=MockStructure("struct1"))
        
        assert ctx.get_cached_sasa() is None
        assert ctx.get_cached_sasa_total() is None
    
    def test_cache_clear(self):
        """Test clearing cache."""
        ctx = EvaluationContext(sample_id="test", structure=MockStructure("struct1"))
        
        sasa_data = {"A-10": 100.0}
        ctx.cache_sasa(sasa_data)
        assert ctx.get_cached_sasa() is not None
        
        ctx.clear_sasa_cache()
        assert ctx.get_cached_sasa() is None


class TestSASACacheMultiStructure:
    """Test cache isolation across different structures."""
    
    def test_different_structures_different_caches(self):
        """Test that different structures have independent caches."""
        struct1 = MockStructure("struct1")
        struct2 = MockStructure("struct2")
        
        ctx1 = EvaluationContext(sample_id="test1", structure=struct1)
        ctx2 = EvaluationContext(sample_id="test2", structure=struct2)
        
        sasa_data1 = {"A-10": 100.0}
        sasa_data2 = {"A-10": 200.0}
        
        ctx1.cache_sasa(sasa_data1)
        ctx2.cache_sasa(sasa_data2)
        
        # Verify isolation
        assert ctx1.get_cached_sasa() == sasa_data1
        assert ctx2.get_cached_sasa() == sasa_data2
    
    def test_same_structure_same_cache(self):
        """Test that reusing same context preserves cache."""
        struct = MockStructure("struct1")
        ctx = EvaluationContext(sample_id="test1", structure=struct)
        
        sasa_data = {"A-10": 100.0}
        ctx.cache_sasa(sasa_data)
        
        # Retrieving from same context should return cached data
        retrieved = ctx.get_cached_sasa()
        assert retrieved == sasa_data
    
    def test_clear_only_affects_current_structure(self):
        """Test that clearing cache only affects current structure."""
        struct1 = MockStructure("struct1")
        struct2 = MockStructure("struct2")
        
        ctx1 = EvaluationContext(sample_id="test1", structure=struct1)
        ctx2 = EvaluationContext(sample_id="test2", structure=struct2)
        
        sasa_data1 = {"A-10": 100.0}
        sasa_data2 = {"A-20": 200.0}
        
        ctx1.cache_sasa(sasa_data1)
        ctx2.cache_sasa(sasa_data2)
        
        ctx1.clear_sasa_cache()
        
        # Only ctx1 cache should be cleared
        assert ctx1.get_cached_sasa() is None
        assert ctx2.get_cached_sasa() == sasa_data2


class TestSASACacheEdgeCases:
    """Test edge cases and error handling."""
    
    def test_none_structure(self):
        """Test caching with None structure."""
        ctx = EvaluationContext(sample_id="test")  # No structure
        
        sasa_data = {"A-10": 100.0}
        ctx.cache_sasa(sasa_data)
        
        # Should use "none" as hash
        assert ctx.get_cached_sasa() == sasa_data
    
    def test_cache_overwrite(self):
        """Test that new cache data overwrites old."""
        ctx = EvaluationContext(sample_id="test", structure=MockStructure("struct1"))
        
        sasa_data1 = {"A-10": 100.0}
        sasa_data2 = {"A-20": 200.0}
        
        ctx.cache_sasa(sasa_data1)
        assert ctx.get_cached_sasa() == sasa_data1
        
        ctx.cache_sasa(sasa_data2)
        assert ctx.get_cached_sasa() == sasa_data2
    
    def test_total_and_residue_data_coexist(self):
        """Test that total and per-residue data can coexist."""
        ctx = EvaluationContext(sample_id="test", structure=MockStructure("struct1"))
        
        sasa_data = {"A-10": 100.0, "A-20": 150.0}
        ctx.cache_sasa(sasa_data)
        ctx.cache_sasa_per_residue(500.0)
        
        # Both should be accessible
        assert ctx.get_cached_sasa("A-10") == 100.0
        assert ctx.get_cached_sasa_total() == 500.0


class TestSASACachePerformance:
    """Test that caching provides performance benefits."""
    
    def test_cache_hit_is_immediate(self):
        """Verify cache retrieval is O(1)."""
        ctx = EvaluationContext(sample_id="test", structure=MockStructure("struct1"))
        
        # Create large cached dataset
        sasa_data = {f"A-{i}": float(i) for i in range(10000)}
        ctx.cache_sasa(sasa_data)
        
        # Retrieve should be very fast
        start = time.time()
        for _ in range(1000):
            ctx.get_cached_sasa("A-5000")
        elapsed = time.time() - start
        
        # Should complete in less than 100ms for 1000 lookups
        assert elapsed < 0.1


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
