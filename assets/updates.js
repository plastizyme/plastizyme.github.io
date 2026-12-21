(() => {
const popup = document.getElementById('popup');
        const signup = document.getElementById('signup');
        const submit = document.getElementById('submit-btn');
        const cancel = document.getElementById('popup-close');
        const message = document.getElementById('signup-message');
        const confirmation = document.getElementById('signup-confirmation');
        const googleFormURL = 'https://docs.google.com/forms/u/0/d/e/1FAIpQLSeDiuTbWxq5goPf8VU1zaawrk_Nq3hOHC9uUgYnvjUZYf0puQ/formResponse';

        document.getElementById('learn-more-btn').addEventListener('click', () => {
            if (!submit.disabled) message.textContent = '';
            confirmation.textContent = '';
            popup.showModal();
        });
        cancel.addEventListener('click', () => popup.close());
        popup.addEventListener('click', event => {
            if (event.target !== popup) return;
            const rect = popup.getBoundingClientRect();
            if (event.clientX < rect.left || event.clientX > rect.right ||
                event.clientY < rect.top || event.clientY > rect.bottom) popup.close();
        });

        signup.addEventListener('submit', async event => {
            event.preventDefault();
            if (submit.disabled) return;
            submit.disabled = true;
            message.textContent = 'Sending your request…';
            try {
                await fetch(googleFormURL, {
                    method: 'POST',
                    body: new FormData(signup),
                    mode: 'no-cors'
                });
                // An opaque response cannot confirm a subscription.
                signup.reset();
                popup.close();
                confirmation.textContent = 'Your signup request was sent.';
            } catch {
                message.textContent = 'We couldn’t send your request. Please try again or email hello@plastizyme.com.';
            } finally {
                submit.disabled = false;
            }
        });
})();
