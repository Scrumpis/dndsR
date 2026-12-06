# The McDonald-Kreitman test is disabled for users in this release (DECISIONS.md, 2026-12-03),
# but its implementation stays under development and its tests keep running. This development-only
# option lifts the release check for the test session; test-mk-disabled.R turns it off again to
# check what users see.
options(dndsR.mk_development = TRUE)
