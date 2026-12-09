// Local builds can keep APPLE_ID / APPLE_APP_SPECIFIC_PASSWORD in a .env file.
// CI uses secrets instead, so a missing .env is normal.
try {
  process.loadEnvFile();
} catch (err) {
  if (err.code !== 'ENOENT') throw err;
}

exports.default = async function notarizing(context) {
  const { electronPlatformName, appOutDir } = context;
  if (electronPlatformName !== 'darwin') {
    return;
  }

  // Unsigned / not-notarized test builds (e.g. the "Build check" workflow, or a
  // local `electron-builder --mac` without Apple credentials): skip instead of fail.
  // The tag-based release workflow does not set this, so a missing secret there
  // is still an error.
  if (process.env.SKIP_NOTARIZE === 'true') {
    console.log('SKIP_NOTARIZE=true: skipping notarization.');
    return;
  }

  // Check if environment variables are set
  if (!process.env.APPLE_ID || !process.env.APPLE_APP_SPECIFIC_PASSWORD) {
    throw new Error('APPLE_ID and APPLE_APP_SPECIFIC_PASSWORD must be set in .env file');
  }

  // @electron/notarize 3 is ESM-only; a dynamic import() works in this CommonJS
  // hook on every supported Node version.
  const { notarize } = await import('@electron/notarize');

  const appName = context.packager.appInfo.productFilename;

  console.log('Notarizing application...');
  console.log(`App path: ${appOutDir}/${appName}.app`);
  
  try {
    await notarize({
      appPath: `${appOutDir}/${appName}.app`,
      appleId: process.env.APPLE_ID,
      appleIdPassword: process.env.APPLE_APP_SPECIFIC_PASSWORD,
      teamId: '3CYD3SH29Q'
    });
  } catch (error) {
    console.error('Notarization failed:', error);
    throw error;
  }
  
  console.log('Notarization complete!');
}; 