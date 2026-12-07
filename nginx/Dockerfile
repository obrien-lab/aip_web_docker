FROM nginx:stable

# Drop the stock "Welcome to nginx" site so every request reaches the app server in nginx.conf
RUN rm -f /etc/nginx/conf.d/default.conf

COPY nginx.conf /etc/nginx/nginx.conf
