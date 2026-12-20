-- One permanent slot per arm. Solver-assisted and direct outputs are different experiments.
CREATE TABLE hotspot_runs (
  mode text NOT NULL CHECK (mode IN ('mock','live')),
  kind text NOT NULL CHECK (kind IN ('direct','assisted')),
  PRIMARY KEY (mode, kind),
  created timestamptz NOT NULL DEFAULT now(),
  status text NOT NULL CHECK (status IN ('pending','valid','invalid','http','network','timeout')),
  ms integer CHECK (ms >= 0),
  model text,
  request jsonb NOT NULL,
  reference_sha256 text NOT NULL CHECK (reference_sha256 ~ '^[0-9a-f]{64}$'),
  calls jsonb NOT NULL CHECK (jsonb_typeof(calls) = 'array'),
  tool_called boolean NOT NULL DEFAULT false,
  result jsonb,
  metrics jsonb,
  CHECK (jsonb_array_length(calls) = CASE WHEN tool_called THEN 2 ELSE 1 END),
  CHECK (NOT tool_called OR kind = 'assisted'),
  CHECK (status <> 'valid' OR kind = 'direct' OR tool_called),
  CHECK ((result IS NOT NULL) = (status = 'valid' AND mode = 'live')),
  CHECK ((metrics IS NOT NULL) = (status = 'valid' AND mode = 'live'))
);
