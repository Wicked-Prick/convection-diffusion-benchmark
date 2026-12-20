-- All pre-upgrade reservations came from the live-only CLI.
ALTER TABLE runs
  ADD COLUMN mode text NOT NULL DEFAULT 'live' CHECK (mode IN ('live','mock')),
  ADD COLUMN metadata jsonb NOT NULL DEFAULT '{}',
  ALTER COLUMN slot SET NOT NULL,
  DROP CONSTRAINT runs_slot_key,
  ADD CONSTRAINT runs_series_slot UNIQUE (mode,slot);
ALTER TABLE runs ALTER COLUMN mode DROP DEFAULT;
