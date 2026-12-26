/**
 * gate.js — AES-256-GCM + PBKDF2-SHA256 password gate for D39 Pathway Studio.
 * Decrypts data/studio.enc.json in-browser using Web Crypto API + DecompressionStream('gzip').
 */
(function () {
  'use strict';

  const PAYLOAD_URL = 'data/studio.enc.json';
  const REMEMBER_KEY = 'spn-pathways-key';

  function normalize(s) {
    return String(s || '').trim().toLowerCase().replace(/\s+/g, '');
  }

  function b64ToBytes(b64) {
    const bin = atob(b64);
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  }

  async function decryptEnvelope(env, password) {
    const baseKey = await crypto.subtle.importKey(
      'raw',
      new TextEncoder().encode(normalize(password)),
      'PBKDF2',
      false,
      ['deriveKey']
    );
    const aesKey = await crypto.subtle.deriveKey(
      {
        name: 'PBKDF2',
        salt: b64ToBytes(env.salt),
        iterations: env.iterations,
        hash: env.hash || 'SHA-256',
      },
      baseKey,
      { name: 'AES-GCM', length: 256 },
      false,
      ['decrypt']
    );
    const gzBuf = await crypto.subtle.decrypt(
      { name: 'AES-GCM', iv: b64ToBytes(env.iv) },
      aesKey,
      b64ToBytes(env.data)
    );
    const stream = new Blob([gzBuf]).stream().pipeThrough(new DecompressionStream('gzip'));
    const text = await new Response(stream).text();
    return JSON.parse(text);
  }

  async function unlockStudio() {
    const gate = document.getElementById('gate');
    const form = document.getElementById('gateform');
    const input = document.getElementById('gatepw');
    const note = document.getElementById('gatenote');

    if (!gate || !form || !input) return null;

    gate.hidden = false;
    document.body.classList.add('is-locked');
    if (window.top === window.self) {
      try { input.focus(); } catch (_) { /* ignore */ }
    }

    if (!window.isSecureContext || !crypto.subtle) {
      note.textContent = 'This page requires HTTPS or localhost to decrypt its data.';
      throw new Error('insecure context');
    }
    if (typeof DecompressionStream === 'undefined') {
      note.textContent = 'This browser cannot unpack gzip streams (DecompressionStream missing).';
      throw new Error('no DecompressionStream');
    }

    note.textContent = 'Loading encrypted D39 database…';
    const resp = await fetch(PAYLOAD_URL, { cache: 'no-cache' });
    if (!resp.ok) {
      note.textContent = `Could not load ${PAYLOAD_URL} (HTTP ${resp.status}).`;
      throw new Error(`payload HTTP ${resp.status}`);
    }
    const env = await resp.json();
    if (env.v !== 1) {
      note.textContent = `Unsupported payload version ${env.v}.`;
      throw new Error(`envelope v${env.v}`);
    }
    note.textContent = '';

    // Check sessionStorage for already-entered password in this tab
    let saved = null;
    try { saved = sessionStorage.getItem(REMEMBER_KEY); } catch (_) { /* private mode */ }
    if (saved) {
      try {
        note.textContent = 'Unlocking…';
        const bundle = await decryptEnvelope(env, saved);
        gate.hidden = true;
        document.body.classList.remove('is-locked');
        return bundle;
      } catch (_) {
        try { sessionStorage.removeItem(REMEMBER_KEY); } catch (_e) { /* ignore */ }
        note.textContent = '';
      }
    }

    return new Promise((resolve) => {
      form.addEventListener('submit', async (ev) => {
        ev.preventDefault();
        const pw = input.value;
        if (!pw) return;
        note.textContent = 'Decrypting D39 studio bundle…';
        form.classList.add('is-busy');
        try {
          const bundle = await decryptEnvelope(env, pw);
          try { sessionStorage.setItem(REMEMBER_KEY, pw); } catch (_) { /* ignore */ }
          gate.hidden = true;
          document.body.classList.remove('is-locked');
          resolve(bundle);
        } catch (_) {
          note.textContent = 'Incorrect password.';
          form.classList.remove('is-busy');
          input.select();
        }
      });
    });
  }

  globalThis.SpnGate = { unlockStudio };
})();
