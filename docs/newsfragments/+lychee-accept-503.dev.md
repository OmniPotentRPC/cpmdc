The documentation link check treats every HTTP 503 as success on the first
response, from any URL.
lychee 0.24.2 retries a rejected status only for 429, so a 503 is not retried.
A code outside the accept list, including 404, still fails.
Links to doi.org stay excluded.
