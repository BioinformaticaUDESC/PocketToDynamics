# Versioned release and Zenodo deposit

No release or DOI has been created by this revision package. Do not replace this
statement with an invented identifier. The source branch is
`revision/frontiers-2029481`; main must remain unchanged until normal review/merge.

1. Review the revision diff, validation report and all unresolved limits. Confirm
   authors, contributor roles, affiliations, corresponding author, funding,
   conflicts and AI disclosure. Confirm rights for all source data and figures.
2. Commit the validated source and record the full commit hash. Run the regression
   tests and fixture appropriate to the final code; preserve commands, resolved
   versions, logs, failures and hashes. CI configuration is not evidence that a
   remote CI run has passed: retain its actual run URL and result after pushing.
3. Choose a new version tag (for example a release candidate if limitations remain)
   and create a release pointing to that exact commit. Do not retag an existing
   published release. Attach source archive, README, license, validation evidence
   and checksum inventory; keep private reviewer correspondence out of the public
   repository/release. Deposit heavy simulation artifacts separately if needed,
   with clear links and licenses.
4. Use Zenodo's supported GitHub/software archival flow, or upload the exact source
   archive to a new software record. Fill in title, version, creators, description,
   license, related GitHub release/commit and associated manuscript metadata.
   Verify any GitHub integration permissions through the account owner. A Git tag
   alone is not evidence that Zenodo has archived it.
5. Inspect the Zenodo draft before publication. Verify files and checksums against
   the tested archive. Publish only the intended public artifacts, then verify the
   actual landing page and **version DOI**. Record the concept DOI separately if
   provided; cite the specific tested version in the manuscript.
6. Update Availability, response letter and citation metadata with the verified
   release URL, version, commit, archival DOI and heavy-data access statement.
   Rebuild and visually inspect the final DOCX/PDF. Obtain explicit approval of the
   exact files and text before uploading to Frontiers manuscript 2029481.

Official guidance checked 11 December 2026:
- https://help.zenodo.org/docs/vcs/archive-software/vcs-upload/
- https://docs.github.com/en/repositories/archiving-a-github-repository/referencing-and-citing-content

The editorial forum displayed “next 2 days” on 11 December 2026. The editor's
message is dated 6 December 2026, 23:29 in the forum. Treat 13 December as the
working deadline, but verify the exact cutoff/time zone in the submission system.
