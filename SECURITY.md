# Report a vulnerability

Keep evidence, affected paths and technical details private. Check [the project's security page](https://github.com/HERRY423/Biomount/security). If GitHub displays **Report a vulnerability**, use the private form and confirm that it names `HERRY423/Biomount`.

If the private form is unavailable, [request a private contact](https://github.com/HERRY423/Biomount/issues/new?title=Private%20contact%20request&body=Please%20provide%20a%20private%20contact%20method.). **That request is public.** Send only the prefilled sentence. Wait for the repository owner to identify a private channel. Verify the sender against [the repository owner](https://github.com/HERRY423) before sharing anything. If a public contact request would put you at risk, wait for a verified private channel.

In private, include the affected release or commit, operating system, component, expected boundary and observed impact. Use synthetic or openly licensed data. Remove keys, bearer tokens, personal information, study paths and raw participant records. Never upload sensitive material to a public issue, PR, workflow log or discussion.

Maintainers should assess affected versions, coordinate a fix and regression test privately and document remediation and affected releases when disclosure is safe. On suspected credential exposure, revoke or rotate the credential through its provider. Let users know which evidence must be checked again.

## Check channel availability

A repository administrator can verify the setting with `gh api repos/HERRY423/Biomount/private-vulnerability-reporting --jq .enabled`. Only `true` confirms activation. A failed permission check leaves the setting unknown. [GitHub documents the setup and reporting flow](https://docs.github.com/en/code-security/security-advisories/working-with-repository-security-advisories/configuring-private-vulnerability-reporting-for-a-repository).
