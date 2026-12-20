-- An immutable reservation for each (environment, method, mesh). Neither
-- previous protocol is migrated, re-used or opened for writing.
CREATE TABLE hotspot_field_runs (
  mode text NOT NULL CHECK (mode IN ('mock','live')),
  kind text NOT NULL CHECK (kind IN ('direct','assisted')),
  n integer NOT NULL CHECK (n IN (16,32,64)),
  PRIMARY KEY (mode,kind,n),
  created timestamptz NOT NULL DEFAULT now(),
  status text NOT NULL CHECK (status IN ('pending','valid','invalid','http','network','timeout','solver_error')),
  model text,
  ms integer CHECK (ms >= 0),
  request jsonb NOT NULL,
  metadata jsonb NOT NULL,
  calls jsonb NOT NULL CHECK (jsonb_typeof(calls) = 'array' AND jsonb_array_length(calls) = 1),
  reference_sha256 text NOT NULL CHECK (reference_sha256 ~ '^[0-9a-f]{64}$'),
  result_bytes bytea CHECK (octet_length(result_bytes) = 8*n*n),
  result_sha256 text CHECK (result_sha256 ~ '^[0-9a-f]{64}$'),
  metrics jsonb,
  tool_called boolean NOT NULL DEFAULT false,
  calculation_id uuid UNIQUE,
  CHECK ((result_bytes IS NOT NULL) = (status = 'valid' AND mode = 'live')),
  CHECK ((result_sha256 IS NOT NULL) = (result_bytes IS NOT NULL)),
  CHECK ((metrics IS NOT NULL) = (result_bytes IS NOT NULL)),
  CHECK (NOT tool_called OR kind='assisted'),
  CHECK (status <> 'valid' OR kind='direct' OR tool_called),
  CHECK ((calculation_id IS NOT NULL) = (tool_called AND status='valid'))
);
