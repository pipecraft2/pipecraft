module.exports = {
  root: true,
  env: {
    node: true,
    browser: true,
    es2022: true,
  },
  extends: ["plugin:vue/essential", "eslint:recommended"],
  parserOptions: {
    ecmaVersion: 2022,
    sourceType: "module",
  },
  rules: {
    // Production builds run ESLint; allow console (debugging / Electron IPC logs).
    "no-console": "off",
    "no-debugger": process.env.NODE_ENV === "production" ? "warn" : "off",
    "no-prototype-builtins": "off",
    // Rules new in eslint-plugin-vue 7-9 that the existing code predates.
    "vue/multi-word-component-names": "off",
    "vue/no-mutating-props": "warn",
  },
};
