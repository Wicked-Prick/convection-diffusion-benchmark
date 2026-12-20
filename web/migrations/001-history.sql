-- Adopt the original tables in place, including existing numerical runs.
CREATE TABLE IF NOT EXISTS experiments (
  id serial PRIMARY KEY, created timestamptz NOT NULL DEFAULT now(),
  n int NOT NULL, dt float8 NOT NULL, t float8 NOT NULL, result jsonb NOT NULL
);
CREATE TABLE IF NOT EXISTS runs (
  id serial PRIMARY KEY, experiment int NOT NULL REFERENCES experiments(id),
  created timestamptz NOT NULL DEFAULT now(),
  slot int UNIQUE CHECK (slot BETWEEN 1 AND 9),
  request jsonb NOT NULL, raw text, result jsonb, status text NOT NULL, ms int, http int
);
CREATE INDEX IF NOT EXISTS runs_experiment ON runs(experiment);
