package cmd

import "testing"

// TestVersionUpdateMessage checks older, equal, newer, and invalid release tags.
func TestVersionUpdateMessage(t *testing.T) {
	const releaseURL = "https://example.org/release"
	for _, tc := range []struct {
		current, latest string
		want            string
	}{
		{"v0.40.0", "v0.39.0", "Your version of seqkit is newer than the latest release (v0.39.0)"},
		{"v0.40.0", "v0.40.0", "You are using the latest version of seqkit"},
		{"v0.9.0", "v0.10.0", "New version available: seqkit v0.10.0 at " + releaseURL},
		{"v0.40.0", "v0.40.0-rc.1", "Your version of seqkit is newer than the latest release (v0.40.0-rc.1)"},
		{"v0.40.0", "latest", ""},
	} {
		got, err := versionUpdateMessage(tc.current, tc.latest, releaseURL)
		if got != tc.want || (tc.want == "") != (err != nil) {
			t.Errorf("current %q, latest %q: got %q (%v), want %q", tc.current, tc.latest, got, err, tc.want)
		}
	}
}
