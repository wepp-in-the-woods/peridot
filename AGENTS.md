# Peridot contributor instructions

## WEPPpy release obligation

Every Peridot commit requires a matching WEPPpy update, including tests, documentation, licensing and merge commits. The author owns the handoff through verification. Follow [Deployment notes for WEPPpy](docs/operations.md#deployment-notes-for-wepppy) after committing and again if integration changes the SHA. Never waive the update because the version string or runtime logic looks unchanged.

Report both source and consumer commit IDs, the release manifest and generated-output checks. Track a pending handoff explicitly until WEPPpy master carries the current Peridot main revision. Never claim publication or deployment from local results.
