// Version shown in the version menu: "stable" on the pages of the link `stable`, which leads to the
// folder of the latest version (e.g., `v0.2.0`), and "dev" on the pages of the development version.
const version_folder = window.location.pathname.match(/\/(stable|dev)\//);
if (version_folder) {
  window.DOCUMENTER_CURRENT_VERSION = version_folder[1];
}
