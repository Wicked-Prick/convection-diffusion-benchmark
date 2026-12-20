-- Distinct permanent reservations for the values-only answer contract.
-- Copy constraints and indexes, never attempts. Existing v1 records stay read-only.
CREATE TABLE hotspot_values_runs (
  LIKE hotspot_runs INCLUDING ALL,
  CHECK (result IS NULL OR
    (jsonb_exists(result, 'values') AND result - 'values' = '{}'::jsonb
     AND jsonb_typeof(result->'values') = 'array'
     AND jsonb_array_length(result->'values') = 16))
);
