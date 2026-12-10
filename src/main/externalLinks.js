import { shell } from "electron";
import log from "electron-log/main";

const ALLOWED_EXTERNAL = /^(https?|mailto):/i;

/** Open a link in the system browser/mail client, only for http(s) and mailto. Returns true if opened. */
export function openExternalIfAllowed(url) {
  if (typeof url !== "string" || !ALLOWED_EXTERNAL.test(url)) {
    log.warn("Blocked external link", url);
    return Promise.resolve(false);
  }
  return shell.openExternal(url).then(() => true);
}
